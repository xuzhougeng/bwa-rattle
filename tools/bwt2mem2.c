/* bwt2mem2: 把 bwa 的索引换成 bwa-mem2 / bwa-mem3 的格式，不重建后缀数组。
 *
 * 用法: bwt2mem2 [-t 线程数] [-u] IN_PREFIX OUT_PREFIX
 *   读 IN_PREFIX.{bwt,sa,pac,ann}，写 OUT_PREFIX.bwt.2bit.64 和 OUT_PREFIX.0123
 *   -u  不写 .0123（bwa-mem3 用不到它，bwa-mem2 要）
 *
 * 两家的 BWT 是同一个，只是排法不同。直接建人类全基因组的索引要几十 GB 内存，这里只把 .bwt 和 .sa 读进内存
 * （人类约 4.7 GB），输出分段算、分段写。结果与 bwa-mem2 v2.3 的 index 逐字节相同，见 scripts/convert_index.sh。
 *
 * .bwt.2bit.64 的布局（都是小端），行数 n = 双链长度 + 1，包括空后缀那一行：
 *   int64 n，int64 count[5]          各碱基之前共有多少。n 总是奇数，所以下面两处“多一个”都用得上
 *   n/64+1 块，每块 64 字节           这一块之前四种碱基的个数，再是四种碱基各自的位图，第一行在最高位
 *   n/8+1 个 int8，再 n/8+1 个 uint32  每 8 行一个坐标的高 8 位、低 32 位
 *   int64                            没有碱基的那一行（bwa 的 primary）
 */
#include <errno.h>
#include <fcntl.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>

#define BLOCK 64     /* 一块多少行 */
#define SA_SHIFT 3   /* 每 2^3 行一个坐标 */
#define PART (1 << 16) /* 一次处理多少块或多少个坐标 */
#define LANES 32

static void die(const char *what, const char *which)
{
	fprintf(stderr, "bwt2mem2: %s: %s%s%s\n", which, what, errno ? ": " : "", errno ? strerror(errno) : "");
	exit(1);
}

static char *path(const char *prefix, const char *suffix)
{
	char *s = malloc(strlen(prefix) + strlen(suffix) + 1);
	if (s == 0) die("out of memory", prefix);
	return strcat(strcpy(s, prefix), suffix);
}

/* 从 at 起读 n 字节；允许末尾缺 slack 字节，缺的不动 */
static void read_at(int fd, const char *fn, void *to, int64_t n, int64_t at, int64_t slack)
{
	int64_t got = 0;
	errno = 0;
	while (got < n) {
		ssize_t k = pread(fd, (char *)to + got, n - got < 1 << 30 ? n - got : 1 << 30, at + got);
		if (k < 0 && errno == EINTR) continue;
		if (k < 0) die("read error", fn);
		if (k == 0) break;
		got += k;
	}
	if (got + slack < n) die("unexpected end of file", fn);
}

static void write_at(int fd, const char *fn, const void *from, int64_t n, int64_t at)
{
	int64_t done = 0;
	errno = 0;
	while (done < n) {
		ssize_t k = pwrite(fd, (const char *)from + done, n - done, at + done);
		if (k < 0 && errno == EINTR) continue;
		if (k <= 0) die("write error", fn);
		done += k;
	}
}

static int open_in(const char *fn, int64_t *size)
{
	struct stat st;
	int fd = open(fn, O_RDONLY);
	if (fd < 0 || fstat(fd, &st) != 0) die("cannot open", fn);
	*size = st.st_size;
	return fd;
}

/* 清零、按 2 MiB 对齐、尽量用大页的内存 */
static void *big_alloc(int64_t n)
{
	void *p = 0;
	n = (n + (2 << 20) - 1) >> 21 << 21;
	if (posix_memalign(&p, 2 << 20, n) != 0) die("out of memory", "index");
#ifdef MADV_HUGEPAGE
	madvise(p, n, MADV_HUGEPAGE);
#endif
	memset(p, 0, n);
	return p;
}

/* ---- bwa 的索引 ---- */
static uint64_t primary, L2[5], seq_len;
static uint64_t *bwt;      /* 每 128 个碱基 8 个字：之前四种碱基的个数，再是 2-bit 碱基（按 u32 排，首个在最高位） */
static uint64_t *sa;       /* 每 sa_intv 行一个坐标；第 0 项是 -1，同 bwa */
static uint64_t sa_intv;
static uint8_t *pac;
static int64_t l_pac;

/* 隔一位取一位，紧排到低 32 位 */
static inline uint64_t squeeze(uint64_t x)
{
	x &= 0x5555555555555555ULL;
	x = (x | x >> 1) & 0x3333333333333333ULL;
	x = (x | x >> 2) & 0x0f0f0f0f0f0f0f0fULL;
	x = (x | x >> 4) & 0x00ff00ff00ff00ffULL;
	x = (x | x >> 8) & 0x0000ffff0000ffffULL;
	return (x | x >> 16) & 0xffffffffULL;
}

/* 第 w 组 32 个碱基，首个在最高位 */
static inline uint64_t word(uint64_t w)
{
	uint64_t x = bwt[(w >> 2) * 8 + 4 + (w & 3)];
	return x << 32 | x >> 32;
}

/* BWT（去掉 primary 那一行以后）里第 x 个起的 64 个碱基编码的高位与低位，首个在最高位 */
static inline void planes(uint64_t x, uint64_t *hi, uint64_t *lo)
{
	uint64_t w = x >> 5, r = x & 31;
	uint64_t a = word(w), b = word(w + 1);
	*hi = squeeze(a >> 1) << 32 | squeeze(b >> 1);
	*lo = squeeze(a) << 32 | squeeze(b);
	if (r) {
		uint64_t c = word(w + 2);
		*hi = *hi << r | squeeze(c >> 1) >> (32 - r);
		*lo = *lo << r | squeeze(c) >> (32 - r);
	}
}

/* 前 x 个碱基里四种各有多少 */
static inline void count4(uint64_t x, int64_t n[4])
{
	const uint64_t *b = bwt + (x >> 7) * 8;
	uint64_t i, rest = x & 127;
	int c;
	for (c = 0; c < 4; ++c) n[c] = b[c];
	for (i = 0; i * 32 < rest; ++i) {
		uint64_t y = b[4 + i] << 32 | b[4 + i] >> 32, left = rest - i * 32;
		uint64_t valid = 0x5555555555555555ULL, hi, lo;
		if (left < 32) valid &= ~0ULL << (64 - 2 * left);
		hi = y >> 1 & valid; lo = y & valid;
		n[0] += __builtin_popcountll(valid & ~(hi | lo));
		n[1] += __builtin_popcountll(lo & ~hi);
		n[2] += __builtin_popcountll(hi & ~lo);
		n[3] += __builtin_popcountll(hi & lo);
	}
}

static inline void touch(uint64_t k)
{
	if (k & (sa_intv - 1)) __builtin_prefetch(bwt + ((k - (k > primary)) >> 7) * 8);
	else __builtin_prefetch(sa + k / sa_intv);
}

/* bwt_invPsi：第 k 行的后缀往前一个碱基所在的行 */
static inline uint64_t back(uint64_t k)
{
	uint64_t x = k - (k > primary), y, i, last = (x & 127) >> 5, n, hi, lo;
	const uint64_t *b = bwt + (x >> 7) * 8;
	int c;
	if (k == primary) return 0;
	y = b[4 + last]; y = y << 32 | y >> 32;
	c = y >> ((~x & 31) << 1) & 3;
	hi = c & 2 ? 0 : ~0ULL; lo = c & 1 ? 0 : ~0ULL;
	n = b[c];
	for (i = 0; i <= last; ++i) {
		uint64_t valid = 0x5555555555555555ULL;
		y = b[4 + i]; y = y << 32 | y >> 32;
		if (i == last) valid &= ~0ULL << ((~x & 31) << 1);
		n += __builtin_popcountll((y ^ hi) >> 1 & (y ^ lo) & valid);
	}
	return L2[c] + n;
}

/* ---- 输出 ---- */
typedef struct { int64_t count[4]; uint64_t bits[4]; } occ_t;

static const char *fn_fm, *fn_ref;
static int fd_fm, fd_ref;
static int64_t n_rows, n_occ, n_sa, at_occ, at_high, at_low, at_end;

static void make_occ(int64_t part, void *space)
{
	occ_t *o = space;
	int64_t beg = part * PART, end = beg + PART < n_occ ? beg + PART : n_occ, i, j;
	for (i = beg; i < end; ++i) {
		occ_t *p = &o[i - beg];
		uint64_t row = (uint64_t)i * BLOCK, x = row - (row > primary), hi, lo;
		memset(p, 0, sizeof *p);
		count4(x, p->count);
		if ((primary < row || primary >= row + BLOCK) && x + BLOCK <= seq_len) {
			planes(x, &hi, &lo);
			p->bits[0] = ~hi & ~lo; p->bits[1] = ~hi & lo; p->bits[2] = hi & ~lo; p->bits[3] = hi & lo;
			continue;
		}
		for (j = 0; j < BLOCK && (int64_t)row + j < n_rows; ++j) {
			uint64_t r = row + j;
			if (r == primary) continue;
			r -= r > primary;
			p->bits[word(r >> 5) >> ((~r & 31) << 1) & 3] |= 1ULL << (BLOCK - 1 - j);
		}
	}
	write_at(fd_fm, fn_fm, o, (end - beg) * sizeof(occ_t), at_occ + beg * sizeof(occ_t));
}

static void make_sa(int64_t part, void *space)
{
	uint32_t *low = space;
	uint8_t *high = (uint8_t *)(low + PART);
	int64_t beg = part * PART, end = beg + PART < n_sa ? beg + PART : n_sa, next = beg;
	struct { uint64_t row, steps; int64_t id; } lane[LANES];
	int n = 0, i;
	while (n < LANES && next < end) {
		lane[n].row = (uint64_t)next << SA_SHIFT; lane[n].steps = 0; lane[n].id = next++;
		touch(lane[n++].row);
	}
	while (n > 0) {
		for (i = 0; i < n; ++i) {
			uint64_t k = lane[i].row, pos;
			if (k & (sa_intv - 1)) {
				lane[i].row = back(k); ++lane[i].steps;
				touch(lane[i].row);
				continue;
			}
			/* 走到第 0 行时由 -1 加出来；从它开始的就是空后缀 */
			pos = k == 0 && lane[i].steps == 0 ? seq_len : sa[k / sa_intv] + lane[i].steps;
			low[lane[i].id - beg] = pos;
			high[lane[i].id - beg] = pos >> 32;
			if (next < end) {
				lane[i].row = (uint64_t)next << SA_SHIFT; lane[i].steps = 0; lane[i].id = next++;
				touch(lane[i].row);
			} else lane[i--] = lane[--n];
		}
	}
	write_at(fd_fm, fn_fm, high, end - beg, at_high + beg);
	write_at(fd_fm, fn_fm, low, (end - beg) * 4, at_low + beg * 4);
}

static void make_ref(int64_t part, void *space)
{
	uint8_t *s = space;
	int64_t beg = part * PART, end = beg + PART < 2 * l_pac ? beg + PART : 2 * l_pac, i;
	for (i = beg; i < end; ++i) {
		int64_t p = i < l_pac ? i : 2 * l_pac - 1 - i;
		int c = pac[p >> 2] >> ((~p & 3) << 1) & 3;
		s[i - beg] = i < l_pac ? c : 3 - c;
	}
	write_at(fd_ref, fn_ref, s, end - beg, beg);
}

/* ---- 分头做 ---- */
static void (*job)(int64_t, void *);
static int64_t n_parts, next_part;

static void *worker(void *unused)
{
	void *space = malloc(PART * sizeof(occ_t));
	int64_t i;
	if (space == 0) die("out of memory", "worker");
	while ((i = __sync_fetch_and_add(&next_part, 1)) < n_parts) job(i, space);
	free(space);
	return unused;
}

static void run(const char *what, void (*f)(int64_t, void *), int64_t n, int n_threads)
{
	pthread_t t[256];
	int i;
	fprintf(stderr, "bwt2mem2: %s\n", what);
	job = f; n_parts = (n + PART - 1) / PART; next_part = 0;
	for (i = 0; i < n_threads; ++i)
		if ((errno = pthread_create(&t[i], 0, worker, 0)) != 0) die("cannot start thread", what);
	for (i = 0; i < n_threads; ++i) pthread_join(t[i], 0);
}

static void finish(int fd, const char *tmp, const char *fn)
{
	errno = 0;
	if (close(fd) != 0 || rename(tmp, fn) != 0) die("cannot finish", fn);
}

int main(int argc, char *argv[])
{
	int n_threads = 4, unpacked = 1, c, i;
	const char *in, *out;
	char *fn;
	uint64_t head[7];
	int64_t size, words, v[6];
	FILE *fp;

	while ((c = getopt(argc, argv, "t:u")) >= 0) {
		if (c == 't') n_threads = atoi(optarg);
		else if (c == 'u') unpacked = 0;
		else return 2;
	}
	if (argc - optind != 2 || n_threads < 1 || n_threads > 256) {
		fprintf(stderr, "usage: bwt2mem2 [-t threads] [-u] IN_PREFIX OUT_PREFIX\n");
		return 2;
	}
	in = argv[optind]; out = argv[optind + 1];

	fn = path(in, ".bwt");
	i = open_in(fn, &size);
	read_at(i, fn, head, 40, 0, 0);
	primary = head[0]; L2[0] = 0;
	for (c = 0; c < 4; ++c) L2[c + 1] = head[c + 1];
	seq_len = L2[4];
	errno = 0;
	if (primary == 0 || primary > seq_len || (size - 40) % 4 != 0) die("not a .bwt file", fn);
	/* bwa 以 u32 计长度，末尾不一定满一块；多留两块，免得越界读 */
	words = ((seq_len >> 7) + 3) * 8;
	bwt = big_alloc(words * 8);
	read_at(i, fn, bwt, size - 40 < words * 8 ? size - 40 : words * 8, 40, 0);
	close(i);
	if (size - 40 < (int64_t)((seq_len + 15) / 16 * 4 + (seq_len + 127) / 128 * 32)) die("file too short", fn);
	if ((seq_len & 127) == 0) /* 最后的空块文件里可能没有 */
		for (c = 0; c < 4; ++c) bwt[(seq_len >> 7) * 8 + c] = L2[c + 1] - L2[c];

	fn = path(in, ".sa");
	i = open_in(fn, &size);
	read_at(i, fn, head, 56, 0, 0);
	sa_intv = head[5];
	errno = 0;
	if (head[0] != primary || head[6] != seq_len || sa_intv == 0 || (sa_intv & (sa_intv - 1))) die("does not match the .bwt", fn);
	sa = big_alloc((seq_len / sa_intv + 1) * 8);
	read_at(i, fn, sa + 1, seq_len / sa_intv * 8, 56, 0);
	sa[0] = -1;
	close(i);

	fn = path(in, ".ann");
	if ((fp = fopen(fn, "r")) == 0 || fscanf(fp, "%lld", (long long *)&l_pac) != 1) die("cannot read", fn);
	fclose(fp);
	errno = 0;
	if (2 * (uint64_t)l_pac != seq_len) die("does not match the .bwt", fn);

	n_rows = seq_len + 1;
	n_occ = n_rows / BLOCK + 1;
	n_sa = (n_rows >> SA_SHIFT) + 1;
	at_occ = 48;
	at_high = at_occ + n_occ * sizeof(occ_t);
	at_low = at_high + n_sa;
	at_end = at_low + n_sa * 4;
	fn_fm = path(out, ".bwt.2bit.64.tmp");
	errno = 0;
	if ((fd_fm = open(fn_fm, O_WRONLY | O_CREAT | O_TRUNC, 0666)) < 0) die("cannot write", fn_fm);
	v[0] = n_rows;
	for (c = 0; c < 5; ++c) v[c + 1] = L2[c];
	write_at(fd_fm, fn_fm, v, 48, 0);
	run("occurrence table", make_occ, n_occ, n_threads);
	run("suffix array", make_sa, n_sa, n_threads);
	v[0] = primary;
	write_at(fd_fm, fn_fm, v, 8, at_end);
	finish(fd_fm, fn_fm, path(out, ".bwt.2bit.64"));
	free(bwt); free(sa);

	if (unpacked) {
		fn = path(in, ".pac");
		i = open_in(fn, &size);
		pac = big_alloc(l_pac / 4 + 1);
		read_at(i, fn, pac, (l_pac + 3) / 4, 0, 0);
		close(i);
		fn_ref = path(out, ".0123.tmp");
		errno = 0;
		if ((fd_ref = open(fn_ref, O_WRONLY | O_CREAT | O_TRUNC, 0666)) < 0) die("cannot write", fn_ref);
		run("unpacked reference", make_ref, 2 * l_pac, n_threads);
		finish(fd_ref, fn_ref, path(out, ".0123"));
	}
	return 0;
}
