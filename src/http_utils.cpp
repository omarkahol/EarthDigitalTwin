#include "http_utils.hpp"

#include <curl/curl.h>

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <thread>
#if !defined(_WIN32)
#include <unistd.h>
#endif

namespace fs = std::filesystem;

namespace http_utils {

namespace {

constexpr const char *kUserAgent = "earth/0.3 (C++20/libcurl)";
std::atomic<bool> g_shutdown{false};
std::atomic<bool> g_curlInitialized{false};

int shutdownProgressCb(void *, curl_off_t, curl_off_t, curl_off_t, curl_off_t) {
    return g_shutdown.load(std::memory_order_acquire) ? 1 : 0;
}

CURL *threadLocalCurl() {
    thread_local struct Guard {
        CURL *handle{nullptr};
        Guard() { handle = curl_easy_init(); }
        ~Guard() {
            if (handle) curl_easy_cleanup(handle);
        }
    } guard;
    return guard.handle;
}

struct BoundedStringSink {
    std::string *out{nullptr};
    size_t maxBytes{kDefaultMaxResponseBytes};
    bool overflowed{false};
};

size_t writeStringBoundedCb(void *ptr, size_t size, size_t nmemb,
                            void *userdata) {
    const size_t total = size * nmemb;
    auto *sink = static_cast<BoundedStringSink *>(userdata);
    if (sink->out->size() + total > sink->maxBytes) {
        sink->overflowed = true;
        return 0; // Abort transfer
    }
    sink->out->append(static_cast<const char *>(ptr), total);
    return total;
}

struct BoundedVecSink {
    std::vector<uint8_t> *out{nullptr};
    size_t maxBytes{kDefaultMaxResponseBytes};
    bool overflowed{false};
};

size_t writeVecBoundedCb(void *ptr, size_t size, size_t nmemb, void *userdata) {
    const size_t total = size * nmemb;
    auto *sink = static_cast<BoundedVecSink *>(userdata);
    if (sink->out->size() + total > sink->maxBytes) {
        sink->overflowed = true;
        return 0;
    }
    const auto *bytes = static_cast<const uint8_t *>(ptr);
    sink->out->insert(sink->out->end(), bytes, bytes + total);
    return total;
}

size_t headerCallback(char *buffer, size_t size, size_t nitems, void *userdata) {
    const size_t total = size * nitems;
    auto *retryAfter = static_cast<int *>(userdata);
    if (total > 12 && strncasecmp(buffer, "Retry-After:", 12) == 0) {
        std::string val(buffer + 12, total - 12);
        size_t start = val.find_first_not_of(" \t\r\n");
        if (start != std::string::npos) {
            val = val.substr(start);
            char *endPtr = nullptr;
            long secs = std::strtol(val.c_str(), &endPtr, 10);
            if (endPtr != val.c_str() &&
                (*endPtr == '\0' ||
                 std::isspace(static_cast<unsigned char>(*endPtr)))) {
                if (secs > 0)
                    *retryAfter = static_cast<int>(std::min<long>(secs, 300));
            } else {
                std::tm tm{};
                char monStr[8]{};
                int day = 0, year = 0, hh = 0, mm = 0, ss = 0;
                if (std::sscanf(val.c_str(), "%*3s, %d %3s %d %d:%d:%d", &day,
                                monStr, &year, &hh, &mm, &ss) == 6) {
                    static constexpr const char *kMonths[] = {
                        "Jan", "Feb", "Mar", "Apr", "May", "Jun",
                        "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"};
                    int mon = -1;
                    for (int m = 0; m < 12; ++m) {
                        if (strncasecmp(monStr, kMonths[m], 3) == 0) {
                            mon = m;
                            break;
                        }
                    }
                    if (mon >= 0) {
                        tm.tm_year = year - 1900;
                        tm.tm_mon = mon;
                        tm.tm_mday = day;
                        tm.tm_hour = hh;
                        tm.tm_min = mm;
                        tm.tm_sec = ss;
#if defined(_WIN32)
                        const time_t target = _mkgmtime(&tm);
#else
                        const time_t target = timegm(&tm);
#endif
                        const time_t now = std::time(nullptr);
                        if (target > now) {
                            *retryAfter = static_cast<int>(
                                std::min<time_t>(target - now, 300));
                        }
                    }
                }
            }
        }
    }
    return total;
}

} // namespace

void initGlobal() {
    bool expected = false;
    if (g_curlInitialized.compare_exchange_strong(expected, true,
                                                  std::memory_order_acq_rel)) {
        curl_global_init(CURL_GLOBAL_DEFAULT);
    }
}

HttpMetrics &HttpMetrics::global() {
    static HttpMetrics instance;
    return instance;
}

void HttpMetrics::reset() {
    requests.store(0, std::memory_order_relaxed);
    bytesDownloaded.store(0, std::memory_order_relaxed);
    cacheHits.store(0, std::memory_order_relaxed);
    cacheMisses.store(0, std::memory_order_relaxed);
    http429Count.store(0, std::memory_order_relaxed);
    liveSuccesses.store(0, std::memory_order_relaxed);
    networkErrors.store(0, std::memory_order_relaxed);
    lastLiveSuccessSec.store(0, std::memory_order_relaxed);
}

HttpMetricsSnapshot HttpMetrics::snapshot() const {
    return HttpMetricsSnapshot{
        requests.load(std::memory_order_relaxed),
        bytesDownloaded.load(std::memory_order_relaxed),
        cacheHits.load(std::memory_order_relaxed),
        cacheMisses.load(std::memory_order_relaxed),
        http429Count.load(std::memory_order_relaxed),
        liveSuccesses.load(std::memory_order_relaxed),
        networkErrors.load(std::memory_order_relaxed),
    };
}

bool httpGetWithStatus(const std::string &url, std::string &outBody,
                       long &outHttpCode, int &outRetryAfterSec,
                       long timeoutSec, bool acceptGzip, size_t maxBytes) {
    outHttpCode = 0;
    outRetryAfterSec = 0;
    outBody.clear();
    if (isShuttingDown()) return false;
    CURL *curl = threadLocalCurl();
    if (!curl) return false;

    BoundedStringSink sink{&outBody, maxBytes, false};
    curl_easy_reset(curl);
    curl_easy_setopt(curl, CURLOPT_URL, url.c_str());
    curl_easy_setopt(curl, CURLOPT_USERAGENT, kUserAgent);
    curl_easy_setopt(curl, CURLOPT_FOLLOWLOCATION, 1L);
    curl_easy_setopt(curl, CURLOPT_MAXREDIRS, 5L);
    curl_easy_setopt(curl, CURLOPT_CONNECTTIMEOUT, 8L);
    curl_easy_setopt(curl, CURLOPT_TIMEOUT, timeoutSec);
    if (maxBytes > 0) {
        curl_easy_setopt(curl, CURLOPT_MAXFILESIZE_LARGE,
                         static_cast<curl_off_t>(maxBytes));
    }
    if (acceptGzip) {
        curl_easy_setopt(curl, CURLOPT_ACCEPT_ENCODING, "");
    }
    curl_easy_setopt(curl, CURLOPT_WRITEFUNCTION, writeStringBoundedCb);
    curl_easy_setopt(curl, CURLOPT_WRITEDATA, &sink);
    curl_easy_setopt(curl, CURLOPT_HEADERFUNCTION, headerCallback);
    curl_easy_setopt(curl, CURLOPT_HEADERDATA, &outRetryAfterSec);
    curl_easy_setopt(curl, CURLOPT_NOPROGRESS, 0L);
    curl_easy_setopt(curl, CURLOPT_XFERINFOFUNCTION, shutdownProgressCb);
    curl_easy_setopt(curl, CURLOPT_NOSIGNAL, 1L);

    HttpMetrics::global().requests.fetch_add(1, std::memory_order_relaxed);
    const CURLcode res = curl_easy_perform(curl);
    curl_easy_getinfo(curl, CURLINFO_RESPONSE_CODE, &outHttpCode);
    HttpMetrics::global().bytesDownloaded.fetch_add(outBody.size(),
                                                    std::memory_order_relaxed);
    if (outHttpCode == 429) {
        HttpMetrics::global().http429Count.fetch_add(1,
                                                     std::memory_order_relaxed);
    }

    if (res != CURLE_OK || sink.overflowed) {
        if (sink.overflowed) outBody.clear();
        HttpMetrics::global().networkErrors.fetch_add(
            1, std::memory_order_relaxed);
        return false;
    }

    const bool ok =
        (outHttpCode >= 200 && outHttpCode < 300) && !outBody.empty();
    if (ok) {
        HttpMetrics::global().liveSuccesses.fetch_add(
            1, std::memory_order_relaxed);
        HttpMetrics::global().lastLiveSuccessSec.store(
            static_cast<int64_t>(std::time(nullptr)),
            std::memory_order_relaxed);
    }
    return ok;
}

bool httpGet(const std::string &url, std::string &outBody, long timeoutSec,
             bool acceptGzip, size_t maxBytes) {
    long code = 0;
    int retryAfter = 0;
    return httpGetWithStatus(url, outBody, code, retryAfter, timeoutSec,
                             acceptGzip, maxBytes);
}

bool httpGetBytes(const std::string &url, std::vector<uint8_t> &outBytes,
                  long &outHttpCode, long timeoutSec, bool acceptGzip,
                  size_t maxBytes) {
    outHttpCode = 0;
    outBytes.clear();
    if (isShuttingDown()) return false;
    CURL *curl = threadLocalCurl();
    if (!curl) return false;

    BoundedVecSink sink{&outBytes, maxBytes, false};
    int dummyRetry = 0;
    curl_easy_reset(curl);
    curl_easy_setopt(curl, CURLOPT_URL, url.c_str());
    curl_easy_setopt(curl, CURLOPT_USERAGENT, kUserAgent);
    curl_easy_setopt(curl, CURLOPT_FOLLOWLOCATION, 1L);
    curl_easy_setopt(curl, CURLOPT_MAXREDIRS, 5L);
    curl_easy_setopt(curl, CURLOPT_CONNECTTIMEOUT, 8L);
    curl_easy_setopt(curl, CURLOPT_TIMEOUT, timeoutSec);
    if (maxBytes > 0) {
        curl_easy_setopt(curl, CURLOPT_MAXFILESIZE_LARGE,
                         static_cast<curl_off_t>(maxBytes));
    }
    if (acceptGzip) {
        curl_easy_setopt(curl, CURLOPT_ACCEPT_ENCODING, "");
    }
    curl_easy_setopt(curl, CURLOPT_WRITEFUNCTION, writeVecBoundedCb);
    curl_easy_setopt(curl, CURLOPT_WRITEDATA, &sink);
    curl_easy_setopt(curl, CURLOPT_HEADERFUNCTION, headerCallback);
    curl_easy_setopt(curl, CURLOPT_HEADERDATA, &dummyRetry);
    curl_easy_setopt(curl, CURLOPT_NOPROGRESS, 0L);
    curl_easy_setopt(curl, CURLOPT_XFERINFOFUNCTION, shutdownProgressCb);
    curl_easy_setopt(curl, CURLOPT_NOSIGNAL, 1L);

    HttpMetrics::global().requests.fetch_add(1, std::memory_order_relaxed);
    const CURLcode res = curl_easy_perform(curl);
    curl_easy_getinfo(curl, CURLINFO_RESPONSE_CODE, &outHttpCode);
    HttpMetrics::global().bytesDownloaded.fetch_add(outBytes.size(),
                                                    std::memory_order_relaxed);
    if (outHttpCode == 429) {
        HttpMetrics::global().http429Count.fetch_add(1,
                                                     std::memory_order_relaxed);
    }

    if (res != CURLE_OK || sink.overflowed) {
        if (sink.overflowed) outBytes.clear();
        HttpMetrics::global().networkErrors.fetch_add(
            1, std::memory_order_relaxed);
        return false;
    }

    const bool ok = (outHttpCode >= 200 && outHttpCode < 300);
    if (ok) {
        HttpMetrics::global().liveSuccesses.fetch_add(
            1, std::memory_order_relaxed);
        HttpMetrics::global().lastLiveSuccessSec.store(
            static_cast<int64_t>(std::time(nullptr)),
            std::memory_order_relaxed);
    }
    return ok;
}

bool httpGetRange(const std::string &url, uint64_t offset, uint64_t length,
                  std::vector<uint8_t> &outBytes, long &outHttpCode,
                  long timeoutSec, size_t maxBytes) {
    outHttpCode = 0;
    outBytes.clear();
    if (length == 0 || isShuttingDown()) return false;
    CURL *curl = threadLocalCurl();
    if (!curl) return false;

    const size_t effectiveCap =
        std::min<size_t>(maxBytes, static_cast<size_t>(length) + 4096);
    BoundedVecSink sink{&outBytes, effectiveCap, false};
    const std::string rangeStr =
        std::to_string(offset) + "-" + std::to_string(offset + length - 1);

    curl_easy_reset(curl);
    curl_easy_setopt(curl, CURLOPT_URL, url.c_str());
    curl_easy_setopt(curl, CURLOPT_USERAGENT, kUserAgent);
    curl_easy_setopt(curl, CURLOPT_RANGE, rangeStr.c_str());
    curl_easy_setopt(curl, CURLOPT_FOLLOWLOCATION, 1L);
    curl_easy_setopt(curl, CURLOPT_MAXREDIRS, 5L);
    curl_easy_setopt(curl, CURLOPT_CONNECTTIMEOUT, 8L);
    curl_easy_setopt(curl, CURLOPT_TIMEOUT, timeoutSec);
    curl_easy_setopt(curl, CURLOPT_WRITEFUNCTION, writeVecBoundedCb);
    curl_easy_setopt(curl, CURLOPT_WRITEDATA, &sink);
    curl_easy_setopt(curl, CURLOPT_NOPROGRESS, 0L);
    curl_easy_setopt(curl, CURLOPT_XFERINFOFUNCTION, shutdownProgressCb);
    curl_easy_setopt(curl, CURLOPT_NOSIGNAL, 1L);

    HttpMetrics::global().requests.fetch_add(1, std::memory_order_relaxed);
    const CURLcode res = curl_easy_perform(curl);
    curl_easy_getinfo(curl, CURLINFO_RESPONSE_CODE, &outHttpCode);
    HttpMetrics::global().bytesDownloaded.fetch_add(outBytes.size(),
                                                    std::memory_order_relaxed);

    if (res != CURLE_OK || sink.overflowed) {
        if (sink.overflowed) outBytes.clear();
        HttpMetrics::global().networkErrors.fetch_add(
            1, std::memory_order_relaxed);
        return false;
    }

    const bool ok = (outHttpCode == 206 || outHttpCode == 200);
    if (ok) {
        HttpMetrics::global().liveSuccesses.fetch_add(
            1, std::memory_order_relaxed);
    }
    return ok;
}

bool readFileString(const std::string &path, std::string &out) {
    std::ifstream in(path, std::ios::binary | std::ios::ate);
    if (!in) return false;
    const auto sz = in.tellg();
    if (sz <= 0) return false;
    out.resize(static_cast<size_t>(sz));
    in.seekg(0, std::ios::beg);
    in.read(out.data(), sz);
    return static_cast<bool>(in);
}

bool writeFileStringAtomic(const std::string &path, const std::string &data) {
    std::error_code ec;
    fs::path p(path);
    if (p.has_parent_path()) {
        fs::create_directories(p.parent_path(), ec);
        if (ec) return false;
    }

    static std::atomic<uint64_t> tmpSeq{0};
#if defined(_WIN32)
    const long pid = 0;
#else
    const long pid = static_cast<long>(::getpid());
#endif
    const std::string tmpPath =
        path + ".tmp." + std::to_string(pid) + "." +
        std::to_string(tmpSeq.fetch_add(1, std::memory_order_relaxed));

    {
        std::ofstream out(tmpPath, std::ios::binary | std::ios::trunc);
        if (!out) return false;
        if (!data.empty()) {
            out.write(data.data(), static_cast<std::streamsize>(data.size()));
        }
        out.flush();
        if (!out) {
            out.close();
            fs::remove(tmpPath, ec);
            return false;
        }
    }

    fs::rename(tmpPath, path, ec);
    if (ec) {
        fs::remove(tmpPath, ec);
        return false;
    }
    return true;
}

bool httpGetCached(const std::string &url, const std::string &cachePath,
                   int ttlSeconds, std::string &outBody, long timeoutSec,
                   size_t maxBytes) {
    std::error_code ec;
    if (!isBypassCache() && ttlSeconds > 0 && fs::exists(cachePath, ec)) {
        const auto mtime = fs::last_write_time(cachePath, ec);
        if (!ec) {
            const auto age = std::chrono::duration_cast<std::chrono::seconds>(
                                 fs::file_time_type::clock::now() - mtime)
                                 .count();
            if (age >= 0 && age < ttlSeconds &&
                readFileString(cachePath, outBody)) {
                HttpMetrics::global().cacheHits.fetch_add(
                    1, std::memory_order_relaxed);
                return true;
            }
        }
    }

    HttpMetrics::global().cacheMisses.fetch_add(1, std::memory_order_relaxed);
    for (int attempt = 0; attempt < 2; ++attempt) {
        if (isShuttingDown()) return false;
        long httpCode = 0;
        int retryAfterSec = 0;
        if (httpGetWithStatus(url, outBody, httpCode, retryAfterSec, timeoutSec,
                              true, maxBytes)) {
            writeFileStringAtomic(cachePath, outBody);
            return true;
        }
        if (isShuttingDown()) return false;
        const bool transientHttp =
            (httpCode == 429 || httpCode == 502 || httpCode == 503 ||
             httpCode == 504);
        if (transientHttp && attempt == 0) {
            const int waitSec =
                (retryAfterSec > 0) ? std::clamp(retryAfterSec, 1, 2) : 1;
            std::this_thread::sleep_for(std::chrono::seconds(waitSec));
            if (isShuttingDown()) return false;
            continue;
        }
        break;
    }

    if (readFileString(cachePath, outBody)) {
        return true;
    }
    return false;
}

namespace {
std::atomic<int> gBypassDepth{0};
} // namespace

void setBypassCache(bool bypass) {
    if (bypass) {
        gBypassDepth.fetch_add(1, std::memory_order_acq_rel);
    } else {
        int prev = gBypassDepth.load(std::memory_order_acquire);
        while (prev > 0 &&
               !gBypassDepth.compare_exchange_weak(
                   prev, prev - 1, std::memory_order_acq_rel)) {
        }
    }
}

bool isBypassCache() {
    return gBypassDepth.load(std::memory_order_acquire) > 0;
}

bool probeConnectivity() {
    if (isShuttingDown()) return false;
    CURL *curl = threadLocalCurl();
    if (!curl) return false;

    static constexpr const char *kProbeUrls[] = {
        "https://connectivitycheck.gstatic.com/generate_204",
        "https://1.1.1.1",
    };
    for (const char *url : kProbeUrls) {
        curl_easy_reset(curl);
        curl_easy_setopt(curl, CURLOPT_URL, url);
        curl_easy_setopt(curl, CURLOPT_USERAGENT, kUserAgent);
        curl_easy_setopt(curl, CURLOPT_NOBODY, 1L);
        curl_easy_setopt(curl, CURLOPT_FOLLOWLOCATION, 0L);
        curl_easy_setopt(curl, CURLOPT_CONNECTTIMEOUT, 2L);
        curl_easy_setopt(curl, CURLOPT_TIMEOUT, 3L);
        curl_easy_setopt(curl, CURLOPT_NOPROGRESS, 0L);
        curl_easy_setopt(curl, CURLOPT_XFERINFOFUNCTION, shutdownProgressCb);
        curl_easy_setopt(curl, CURLOPT_NOSIGNAL, 1L);
        if (curl_easy_perform(curl) == CURLE_OK) {
            HttpMetrics::global().lastLiveSuccessSec.store(
                static_cast<int64_t>(std::time(nullptr)),
                std::memory_order_relaxed);
            return true;
        }
    }
    return false;
}

void requestGlobalShutdown() {
    g_shutdown.store(true, std::memory_order_release);
}

bool isShuttingDown() {
    return g_shutdown.load(std::memory_order_acquire);
}

} // namespace http_utils
