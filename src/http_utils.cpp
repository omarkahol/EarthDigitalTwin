#include "http_utils.hpp"

#include <curl/curl.h>

#include <algorithm>
#include <chrono>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <mutex>
#include <thread>

namespace fs = std::filesystem;

namespace http_utils {

namespace {

constexpr const char *kUserAgent = "EarthMeteoViewer/0.2 (SDL3-GPU)";
std::atomic<bool> g_shutdown{false};

int shutdownProgressCb(void *, curl_off_t, curl_off_t, curl_off_t, curl_off_t) {
    return g_shutdown.load(std::memory_order_acquire) ? 1 : 0;
}

void ensureCurlInit() {
    static std::once_flag flag;
    std::call_once(flag, []() { curl_global_init(CURL_GLOBAL_DEFAULT); });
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

size_t writeCallback(void *ptr, size_t size, size_t nmemb, void *userdata) {
    const size_t total = size * nmemb;
    auto *out = static_cast<std::string *>(userdata);
    out->append(static_cast<const char *>(ptr), total);
    return total;
}

size_t headerCallback(char *buffer, size_t size, size_t nitems, void *userdata) {
    const size_t total = size * nitems;
    auto *retryAfter = static_cast<int *>(userdata);
    if (total > 12 && strncasecmp(buffer, "Retry-After:", 12) == 0) {
        std::string val(buffer + 12, total - 12);
        // Trim leading whitespace
        size_t start = val.find_first_not_of(" \t\r\n");
        if (start != std::string::npos) {
            val = val.substr(start);
            // Try integer seconds first
            char *endPtr = nullptr;
            long secs = std::strtol(val.c_str(), &endPtr, 10);
            if (endPtr != val.c_str() &&
                (*endPtr == '\0' || std::isspace(static_cast<unsigned char>(*endPtr)))) {
                if (secs > 0) *retryAfter = static_cast<int>(std::min<long>(secs, 300));
            } else {
                // Try HTTP-date (IMF-fixdate: "Wed, 21 Oct 2015 07:28:00 GMT")
                std::tm tm{};
                char monStr[8]{};
                int day = 0, year = 0, hh = 0, mm = 0, ss = 0;
                if (std::sscanf(val.c_str(), "%*3s, %d %3s %d %d:%d:%d",
                                &day, monStr, &year, &hh, &mm, &ss) == 6) {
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
                       long timeoutSec, bool acceptGzip) {
    outHttpCode = 0;
    outRetryAfterSec = 0;
    outBody.clear();
    if (isShuttingDown()) return false;
    ensureCurlInit();
    CURL *curl = threadLocalCurl();
    if (!curl) return false;

    curl_easy_reset(curl);
    curl_easy_setopt(curl, CURLOPT_URL, url.c_str());
    curl_easy_setopt(curl, CURLOPT_USERAGENT, kUserAgent);
    curl_easy_setopt(curl, CURLOPT_FOLLOWLOCATION, 1L);
    curl_easy_setopt(curl, CURLOPT_CONNECTTIMEOUT, 8L);
    curl_easy_setopt(curl, CURLOPT_TIMEOUT, timeoutSec);
    if (acceptGzip) {
        curl_easy_setopt(curl, CURLOPT_ACCEPT_ENCODING, "");
    }
    curl_easy_setopt(curl, CURLOPT_WRITEFUNCTION, writeCallback);
    curl_easy_setopt(curl, CURLOPT_WRITEDATA, &outBody);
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

    if (res != CURLE_OK) {
        HttpMetrics::global().networkErrors.fetch_add(
            1, std::memory_order_relaxed);
        return false;
    }

    const bool ok = (outHttpCode >= 200 && outHttpCode < 300) &&
                    !outBody.empty();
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
             bool acceptGzip) {
    long code = 0;
    int retryAfter = 0;
    return httpGetWithStatus(url, outBody, code, retryAfter, timeoutSec,
                             acceptGzip);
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
    const std::string tmpPath =
        path + ".tmp." +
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
                   int ttlSeconds, std::string &outBody, long timeoutSec) {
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
        if (httpGetWithStatus(url, outBody, httpCode, retryAfterSec,
                              timeoutSec, true)) {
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

    // Stale fallback if network failed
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
    ensureCurlInit();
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
