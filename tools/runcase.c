/* runcase: 以指定的 argv[0] 运行一个程序，重定向三个标准流，限时，
 * 并记录墙钟时间、CPU 时间和峰值内存。
 *
 * 用它而不是 time/timeout/`exec -a`，是因为 GNU time 与 BSD time 的选项和单位
 * 不同，timeout 也不是 POSIX 工具。
 *
 * runcase [-a argv0] [-C 工作目录] [-T 秒] [-i stdin] [-o stdout] [-e stderr]
 *         [-s 统计文件] [-n MB] [-m MB] [-l 锁文件] -- 可执行文件 [参数...]
 * 统计文件一行：退出码 墙钟秒 用户态秒 内核态秒 峰值内存KiB
 * 退出码：程序自己的退出码；被信号杀死时为 128+信号（超时 = 142，即 SIGALRM）。
 * 没有交换分区的机器上跑占内存的程序时（只在 Linux 上有效）：
 *   -n MB    可用内存（/proc/meminfo 的 MemAvailable）少于这么多就不启动，退出码 126
 *   -m MB    运行中可用内存低于这么多，就结束这个程序和它启动的子进程（它们自成一个进程组，别的都不碰），
 *            退出码 137，并在 stderr 说明
 *   -l FILE  先拿到这个文件的排他锁，拿不到就等。用同一个锁文件的程序因此一次只有一个在跑
 * 可执行文件应为绝对路径（它在切换工作目录之后才被 exec）。
 */
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <errno.h>
#include <fcntl.h>
#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/file.h>
#include <sys/resource.h>
#include <sys/time.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

static void fail(const char *what)
{
	fprintf(stderr, "runcase: %s: %s\n", what, strerror(errno));
	_exit(127);
}

static void redirect(const char *fn, int flags, int target)
{
	int fd;
	if (fn == 0) return;
	if ((fd = open(fn, flags, 0644)) < 0) fail(fn);
	if (fd != target) {
		if (dup2(fd, target) < 0) fail("dup2");
		close(fd);
	}
}

/* 可用内存的 MB 数；不知道时返回 -1 */
static long available(void)
{
	char line[256];
	long kb = -1;
	FILE *fp = fopen("/proc/meminfo", "r");
	if (fp == 0) return -1;
	while (fgets(line, sizeof line, fp))
		if (sscanf(line, "MemAvailable: %ld", &kb) == 1) break;
	fclose(fp);
	return kb < 0? -1 : kb / 1024;
}

static volatile pid_t child;
static void tick(int sig) { (void)sig; } /* 只为了让 wait4 返回 EINTR */
static void pass_on(int sig) { kill(-child, sig); } /* 子进程不在前台进程组里，Ctrl-C 要转给它 */

int main(int argc, char *argv[])
{
	const char *argv0 = 0, *dir = 0, *in = 0, *out = 0, *err = 0, *stat = 0, *lock = 0, *exe;
	int c, status, rc, limit = 0, killed = 0;
	long need = 0, least = 0, mb;
	struct timeval t0, t1;
	struct rusage ru;
	pid_t pid;
	double wall;
	long rss;

	while ((c = getopt(argc, argv, "a:C:T:i:o:e:s:n:m:l:")) >= 0) {
		if (c == 'a') argv0 = optarg;
		else if (c == 'C') dir = optarg;
		else if (c == 'T') limit = atoi(optarg);
		else if (c == 'i') in = optarg;
		else if (c == 'o') out = optarg;
		else if (c == 'e') err = optarg;
		else if (c == 's') stat = optarg;
		else if (c == 'n') need = atol(optarg);
		else if (c == 'm') least = atol(optarg);
		else if (c == 'l') lock = optarg;
		else return 127;
	}
	if (optind >= argc) {
		fprintf(stderr, "usage: runcase [options] -- exe [args]\n");
		return 127;
	}
	exe = argv[optind];
	if (lock) { /* 描述符留给子进程：万一 runcase 先没了，锁仍然占着，直到程序结束 */
		int fd = open(lock, O_RDWR | O_CREAT, 0644);
		if (fd < 0) fail(lock);
		while (flock(fd, LOCK_EX) < 0)
			if (errno != EINTR) fail(lock);
	}
	if (need > 0 && (mb = available()) >= 0 && mb < need) {
		fprintf(stderr, "runcase: only %ld MB of memory available, %ld MB wanted; not started: %s\n", mb, need, exe);
		return 126;
	}
	gettimeofday(&t0, 0);
	if ((pid = fork()) < 0) fail("fork");
	if (pid == 0) {
		redirect(in, O_RDONLY, 0);
		redirect(out, O_WRONLY | O_CREAT | O_TRUNC, 1);
		redirect(err, O_WRONLY | O_CREAT | O_TRUNC, 2);
		if (dir && chdir(dir) != 0) fail(dir);
		if (least > 0) setpgid(0, 0);
		if (limit > 0) { /* alarm 在 exec 后仍然有效 */
			signal(SIGALRM, SIG_DFL);
			alarm(limit);
		}
		if (argv0) argv[optind] = (char*)argv0;
		execv(exe, argv + optind);
		fail(exe);
	}
	if (least > 0) { /* 每 0.2 秒醒来看一次。子进程还没被 wait 掉，pid 不会是别人的 */
		struct sigaction sa;
		struct itimerval every = { { 0, 200000 }, { 0, 200000 } };
		setpgid(pid, pid); /* 父子都设一次，谁先运行都行 */
		child = pid;
		memset(&sa, 0, sizeof sa);
		sa.sa_handler = pass_on;
		sigaction(SIGINT, &sa, 0);
		sigaction(SIGTERM, &sa, 0);
		sa.sa_handler = tick;
		sigaction(SIGALRM, &sa, 0);
		setitimer(ITIMER_REAL, &every, 0);
	}
	while (wait4(pid, &status, 0, &ru) < 0) {
		if (errno != EINTR) fail("wait4");
		if (least > 0 && !killed && (mb = available()) >= 0 && mb < least) {
			killed = 1;
			kill(-pid, SIGKILL);
			fprintf(stderr, "runcase: only %ld MB of memory available, less than %ld MB; killed: %s\n", mb, least, exe);
		}
	}
	gettimeofday(&t1, 0);
	rc = WIFEXITED(status)? WEXITSTATUS(status) : 128 + WTERMSIG(status);
	wall = (t1.tv_sec - t0.tv_sec) + (t1.tv_usec - t0.tv_usec) * 1e-6;
	rss = ru.ru_maxrss;
#ifdef __APPLE__
	rss /= 1024; /* macOS 以字节计，Linux 以 KiB 计 */
#endif
	if (stat) {
		FILE *fp = fopen(stat, "w");
		if (fp == 0) fail(stat);
		fprintf(fp, "%d %.3f %.3f %.3f %ld\n", rc, wall,
				ru.ru_utime.tv_sec + ru.ru_utime.tv_usec * 1e-6,
				ru.ru_stime.tv_sec + ru.ru_stime.tv_usec * 1e-6, rss);
		fclose(fp);
	}
	return rc;
}
