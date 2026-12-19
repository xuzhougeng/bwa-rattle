/* runcase: 以指定的 argv[0] 运行一个程序，重定向三个标准流，限时，
 * 并记录墙钟时间、CPU 时间和峰值内存。
 *
 * 用它而不是 time/timeout/`exec -a`，是因为 GNU time 与 BSD time 的选项和单位
 * 不同，timeout 也不是 POSIX 工具。
 *
 * runcase [-a argv0] [-C 工作目录] [-T 秒] [-i stdin] [-o stdout] [-e stderr]
 *         [-s 统计文件] -- 可执行文件 [参数...]
 * 统计文件一行：退出码 墙钟秒 用户态秒 内核态秒 峰值内存KiB
 * 退出码：程序自己的退出码；被信号杀死时为 128+信号（超时 = 142，即 SIGALRM）。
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

int main(int argc, char *argv[])
{
	const char *argv0 = 0, *dir = 0, *in = 0, *out = 0, *err = 0, *stat = 0, *exe;
	int c, status, rc, limit = 0;
	struct timeval t0, t1;
	struct rusage ru;
	pid_t pid;
	double wall;
	long rss;

	while ((c = getopt(argc, argv, "a:C:T:i:o:e:s:")) >= 0) {
		if (c == 'a') argv0 = optarg;
		else if (c == 'C') dir = optarg;
		else if (c == 'T') limit = atoi(optarg);
		else if (c == 'i') in = optarg;
		else if (c == 'o') out = optarg;
		else if (c == 'e') err = optarg;
		else if (c == 's') stat = optarg;
		else return 127;
	}
	if (optind >= argc) {
		fprintf(stderr, "usage: runcase [options] -- exe [args]\n");
		return 127;
	}
	exe = argv[optind];
	gettimeofday(&t0, 0);
	if ((pid = fork()) < 0) fail("fork");
	if (pid == 0) {
		redirect(in, O_RDONLY, 0);
		redirect(out, O_WRONLY | O_CREAT | O_TRUNC, 1);
		redirect(err, O_WRONLY | O_CREAT | O_TRUNC, 2);
		if (dir && chdir(dir) != 0) fail(dir);
		if (limit > 0) { /* alarm 在 exec 后仍然有效 */
			signal(SIGALRM, SIG_DFL);
			alarm(limit);
		}
		if (argv0) argv[optind] = (char*)argv0;
		execv(exe, argv + optind);
		fail(exe);
	}
	while (wait4(pid, &status, 0, &ru) < 0)
		if (errno != EINTR) fail("wait4");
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
