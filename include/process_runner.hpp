#pragma once

#include <atomic>
#include <string>
#include <vector>

namespace earth {

struct ProcessResult {
    int exitCode{-1};
    bool launched{false};
    bool cancelled{false};
    bool timedOut{false};
    std::string output; // Combined stdout + stderr (capped)
};

// Executes argv[0] directly via posix_spawn (no shell) with combined
// stdout/stderr capture, optional cancellation flag, and timeout.
ProcessResult runProcess(const std::vector<std::string> &argv,
                         const std::atomic<bool> *cancelFlag = nullptr,
                         int timeoutSec = 300);

} // namespace earth
