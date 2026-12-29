#pragma once

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace http_utils {

inline constexpr size_t kDefaultMaxResponseBytes = 64ULL * 1024ULL * 1024ULL; // 64 MiB

// Must be called once on the main thread before spawning worker threads.
void initGlobal();

struct HttpRuntime {
    HttpRuntime() { initGlobal(); }
    ~HttpRuntime() = default;
    HttpRuntime(const HttpRuntime &) = delete;
    HttpRuntime &operator=(const HttpRuntime &) = delete;
};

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
                       long timeoutSec = 20L, bool acceptGzip = true,
                       size_t maxBytes = kDefaultMaxResponseBytes);

// Convenience wrapper returning true on 2xx with non-empty body.
bool httpGet(const std::string &url, std::string &outBody,
             long timeoutSec = 20L, bool acceptGzip = true,
             size_t maxBytes = kDefaultMaxResponseBytes);

// Binary GET returning std::vector<uint8_t>.
bool httpGetBytes(const std::string &url, std::vector<uint8_t> &outBytes,
                  long &outHttpCode, long timeoutSec = 20L,
                  bool acceptGzip = true,
                  size_t maxBytes = kDefaultMaxResponseBytes);

// HTTP Byte-Range GET (e.g. for COG / PMTiles).
bool httpGetRange(const std::string &url, uint64_t offset, uint64_t length,
                  std::vector<uint8_t> &outBytes, long &outHttpCode,
                  long timeoutSec = 20L,
                  size_t maxBytes = kDefaultMaxResponseBytes);

// Atomic file read/write helpers (PID-scoped .tmp.<pid>.<seq> + rename).
bool readFileString(const std::string &path, std::string &out);
bool writeFileStringAtomic(const std::string &path, const std::string &data);

// Disk-cached HTTP GET with TTL (seconds). Records cacheHits / cacheMisses.
bool httpGetCached(const std::string &url, const std::string &cachePath,
                   int ttlSeconds, std::string &outBody,
                   long timeoutSec = 20L,
                   size_t maxBytes = kDefaultMaxResponseBytes);

// Global cache-bypass flag for explicit "Refresh Data" actions.
void setBypassCache(bool bypass);
bool isBypassCache();

// Lightweight reachability probe (HEAD/204 with short timeout).
bool probeConnectivity();

// Global shutdown signal: aborts in-flight libcurl transfers immediately.
void requestGlobalShutdown();
bool isShuttingDown();

} // namespace http_utils
