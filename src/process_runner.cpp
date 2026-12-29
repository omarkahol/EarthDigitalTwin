#include "process_runner.hpp"

#include <chrono>
#include <csignal>
#include <cstring>
#include <errno.h>
#include <fcntl.h>
#include <poll.h>
#include <spawn.h>
#include <sys/types.h>
#include <sys/wait.h>
#include <unistd.h>

extern char **environ;

namespace earth {

namespace {
constexpr size_t kMaxCapturedOutputBytes = 256ULL * 1024ULL;
} // namespace

ProcessResult runProcess(const std::vector<std::string> &argv,
                         const std::atomic<bool> *cancelFlag, int timeoutSec) {
    ProcessResult res;
    if (argv.empty()) return res;

    int pipeFds[2]{-1, -1};
    if (::pipe(pipeFds) != 0) {
        res.output = std::string("pipe() failed: ") + std::strerror(errno);
        return res;
    }

    // Set close-on-exec on both ends; read end non-blocking
    ::fcntl(pipeFds[0], F_SETFD, FD_CLOEXEC);
    ::fcntl(pipeFds[1], F_SETFD, FD_CLOEXEC);
    const int flags = ::fcntl(pipeFds[0], F_GETFL, 0);
    if (flags >= 0) {
        ::fcntl(pipeFds[0], F_SETFL, flags | O_NONBLOCK);
    }

    posix_spawn_file_actions_t actions;
    posix_spawn_file_actions_init(&actions);
    posix_spawn_file_actions_adddup2(&actions, pipeFds[1], STDOUT_FILENO);
    posix_spawn_file_actions_adddup2(&actions, pipeFds[1], STDERR_FILENO);
    posix_spawn_file_actions_addclose(&actions, pipeFds[0]);
    posix_spawn_file_actions_addclose(&actions, pipeFds[1]);

    std::vector<char *> cArgv;
    cArgv.reserve(argv.size() + 1);
    for (const auto &s : argv) {
        cArgv.push_back(const_cast<char *>(s.c_str()));
    }
    cArgv.push_back(nullptr);

    pid_t pid = -1;
    const int spawnRc = ::posix_spawnp(&pid, cArgv[0], &actions, nullptr,
                                       cArgv.data(), environ);
    posix_spawn_file_actions_destroy(&actions);
    ::close(pipeFds[1]);

    if (spawnRc != 0) {
        ::close(pipeFds[0]);
        res.output =
            std::string("posix_spawnp() failed: ") + std::strerror(spawnRc);
        return res;
    }

    res.launched = true;
    const auto startTime = std::chrono::steady_clock::now();
    bool termSent = false;
    auto termTime = std::chrono::steady_clock::time_point{};
    bool pipeOpen = true;
    bool childDone = false;
    int waitStatus = 0;

    auto drainPipe = [&]() {
        char buf[4096];
        for (;;) {
            const ssize_t n = ::read(pipeFds[0], buf, sizeof(buf));
            if (n > 0) {
                const size_t avail =
                    (res.output.size() < kMaxCapturedOutputBytes)
                        ? (kMaxCapturedOutputBytes - res.output.size())
                        : 0;
                if (avail > 0) {
                    const size_t take =
                        std::min(avail, static_cast<size_t>(n));
                    res.output.append(buf, take);
                }
            } else if (n == 0) {
                pipeOpen = false;
                break;
            } else {
                if (errno == EAGAIN || errno == EWOULDBLOCK) break;
                pipeOpen = false;
                break;
            }
        }
    };

    while (!childDone || pipeOpen) {
        if (pipeOpen) {
            struct pollfd pfd{};
            pfd.fd = pipeFds[0];
            pfd.events = POLLIN;
            ::poll(&pfd, 1, 50);
            drainPipe();
        } else {
            struct timespec ts{0, 20000000L}; // 20 ms
            ::nanosleep(&ts, nullptr);
        }

        if (!childDone) {
            const pid_t w = ::waitpid(pid, &waitStatus, WNOHANG);
            if (w == pid) {
                childDone = true;
            } else if (w < 0 && errno != EINTR) {
                childDone = true;
            }
        }

        if (!childDone) {
            const auto now = std::chrono::steady_clock::now();
            const bool wantCancel =
                (cancelFlag && cancelFlag->load(std::memory_order_acquire));
            const bool wantTimeout =
                (timeoutSec > 0 &&
                 std::chrono::duration_cast<std::chrono::seconds>(now -
                                                                  startTime)
                         .count() >= timeoutSec);
            if (wantCancel || wantTimeout) {
                if (wantCancel) res.cancelled = true;
                if (wantTimeout) res.timedOut = true;
                if (!termSent) {
                    ::kill(pid, SIGTERM);
                    termSent = true;
                    termTime = now;
                } else if (std::chrono::duration_cast<
                               std::chrono::milliseconds>(now - termTime)
                               .count() >= 1000) {
                    ::kill(pid, SIGKILL);
                }
            }
        }
    }

    ::close(pipeFds[0]);

    if (WIFEXITED(waitStatus)) {
        res.exitCode = WEXITSTATUS(waitStatus);
    } else if (WIFSIGNALED(waitStatus)) {
        res.exitCode = 128 + WTERMSIG(waitStatus);
    } else {
        res.exitCode = -1;
    }
    return res;
}

} // namespace earth
