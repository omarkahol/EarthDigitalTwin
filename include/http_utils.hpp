#pragma once

#include <atomic>
#include <cstdint>
#include <string>

namespace http_utils {

struct HttpMetricsSnapshot {
    uint64_t requests{0};
    uint64_t bytesDownloaded{0};
    uint64_t cacheHits{0};
    uint64_t cacheMisses{0};
    uint64_t http429Count{0};
    uint64_t liveSuccesses{0};
    uint64_t networkErrors{0};
};

struct HttpMetrics {
    static HttpMetrics &global();

    std::atomic<uint64_t> requests{0};
    std::atomic<uint64_t> bytesDownloaded{0};
    std::atomic<uint64_t> cacheHits{0};
    std::atomic<uint64_t> cacheMisses{0};
    std::atomic<uint64_t> http429Count{0};
    std::atomic<uint64_t> liveSuccesses{0};
    std::atomic<uint64_t> networkErrors{0};
    std::atomic<int64_t> lastLiveSuccessSec{0};

    void reset();
    HttpMetricsSnapshot snapshot() const;
};

// Thread-local libcurl GET returning HTTP status code and optional Retry-After (seconds).
bool httpGetWithStatus(const std::string &url, std::string &outBody,
                       long &outHttpCode, int &outRetryAfterSec,
                       long timeoutSec = 20L, bool acceptGzip = true);

// Convenience wrapper returning true on 2xx with non-empty body.
bool httpGet(const std::string &url, std::string &outBody,
             long timeoutSec = 20L, bool acceptGzip = true);

// Atomic file read/write helpers.
bool readFileString(const std::string &path, std::string &out);
bool writeFileStringAtomic(const std::string &path, const std::string &data);

// Disk-cached HTTP GET with TTL (seconds). Records cacheHits / cacheMisses.
bool httpGetCached(const std::string &url, const std::string &cachePath,
                   int ttlSeconds, std::string &outBody,
                   long timeoutSec = 20L);

// Global cache-bypass flag for explicit "Refresh Data" actions.
void setBypassCache(bool bypass);
bool isBypassCache();

// Lightweight reachability probe (HEAD/204 with short timeout).
bool probeConnectivity();

// Global shutdown signal: aborts in-flight libcurl transfers immediately.
void requestGlobalShutdown();
bool isShuttingDown();

} // namespace http_utils
