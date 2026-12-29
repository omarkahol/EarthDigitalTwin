#include "data_cache.hpp"

#include <curl/curl.h>

#include <atomic>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <utility>

namespace fs = std::filesystem;

namespace {

constexpr const char *kUserAgent = "EarthMeteoViewer/0.1 (SDL3-GPU)";

size_t curlWriteStringCallback(void *ptr, size_t size, size_t nmemb,
                               void *userdata) {
    const size_t total = size * nmemb;
    auto *out = static_cast<std::string *>(userdata);
    out->append(static_cast<const char *>(ptr), total);
    return total;
}

CURL *threadLocalCurl() {
    thread_local struct CurlGuard {
        CURL *handle{nullptr};
        CurlGuard() { handle = curl_easy_init(); }
        ~CurlGuard() {
            if (handle) curl_easy_cleanup(handle);
        }
    } guard;
    return guard.handle;
}

void ensureCurlGlobalInit() {
    static std::once_flag curlInitFlag;
    std::call_once(curlInitFlag, []() { curl_global_init(CURL_GLOBAL_DEFAULT); });
}

bool httpGetString(const std::string &url, std::string &outBody,
                   long &httpCode) {
    ensureCurlGlobalInit();
    CURL *curl = threadLocalCurl();
    if (!curl) return false;

    outBody.clear();
    curl_easy_reset(curl);
    curl_easy_setopt(curl, CURLOPT_URL, url.c_str());
    curl_easy_setopt(curl, CURLOPT_USERAGENT, kUserAgent);
    curl_easy_setopt(curl, CURLOPT_FOLLOWLOCATION, 1L);
    curl_easy_setopt(curl, CURLOPT_CONNECTTIMEOUT, 5L);
    curl_easy_setopt(curl, CURLOPT_TIMEOUT, 15L);
    curl_easy_setopt(curl, CURLOPT_ACCEPT_ENCODING, "");
    curl_easy_setopt(curl, CURLOPT_WRITEFUNCTION, curlWriteStringCallback);
    curl_easy_setopt(curl, CURLOPT_WRITEDATA, &outBody);
    curl_easy_setopt(curl, CURLOPT_NOSIGNAL, 1L);

    const CURLcode res = curl_easy_perform(curl);
    httpCode = 0;
    curl_easy_getinfo(curl, CURLINFO_RESPONSE_CODE, &httpCode);
    return (res == CURLE_OK) && (httpCode >= 200 && httpCode < 300);
}

std::string sanitizeSegment(const std::string &s) {
    std::string out;
    out.reserve(s.size());
    for (char c : s) {
        if (c == '/' || c == '\\' || c == ':' || c == '\0') {
            out.push_back('_');
        } else {
            out.push_back(c);
        }
    }
    if (out.empty() || out == "." || out == "..") {
        return "_";
    }
    return out;
}

bool readFileToString(const fs::path &path, std::string &out) {
    std::ifstream in(path, std::ios::binary | std::ios::ate);
    if (!in) return false;
    const auto sz = in.tellg();
    if (sz <= 0) return false;
    out.resize(static_cast<size_t>(sz));
    in.seekg(0, std::ios::beg);
    in.read(out.data(), sz);
    return static_cast<bool>(in);
}

bool writeFileAtomic(const fs::path &path, const std::string &data) {
    std::error_code ec;
    fs::create_directories(path.parent_path(), ec);
    if (ec) return false;

    static std::atomic<uint64_t> tmpCounter{0};
    const uint64_t seq = tmpCounter.fetch_add(1, std::memory_order_relaxed);
    const fs::path tmpPath =
        path.string() + ".tmp." + std::to_string(seq);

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

} // namespace

DataCache::DataCache(std::string rootDir) : rootDir_(std::move(rootDir)) {}

void DataCache::evictIfNeededLocked(
    std::chrono::steady_clock::time_point nowSteady, int ttlSeconds) {
    if (ramCache_.size() < kMaxRamEntries) return;
    // First pass: drop expired entries.
    if (ttlSeconds > 0) {
        for (auto it = ramCache_.begin(); it != ramCache_.end();) {
            const auto ageSec =
                std::chrono::duration_cast<std::chrono::seconds>(
                    nowSteady - it->second.fetchedAt)
                    .count();
            if (ageSec < 0 || ageSec >= ttlSeconds) {
                it = ramCache_.erase(it);
            } else {
                ++it;
            }
        }
    }
    // Second pass: if still at/over capacity, evict the oldest entry.
    while (ramCache_.size() >= kMaxRamEntries) {
        auto oldest = ramCache_.begin();
        for (auto it = std::next(oldest); it != ramCache_.end(); ++it) {
            if (it->second.fetchedAt < oldest->second.fetchedAt) {
                oldest = it;
            }
        }
        ramCache_.erase(oldest);
    }
}

bool DataCache::fetchWithTTL(const std::string &ns, const std::string &key,
                             const std::string &url, int ttlSeconds,
                             std::string &outBody) {
    const std::string safeNs = sanitizeSegment(ns);
    const std::string safeKey = sanitizeSegment(key);
    const std::string ramKey = safeNs + "/" + safeKey;
    const auto nowSteady = std::chrono::steady_clock::now();

    // 1. L1 RAM cache check
    std::string staleRamBody;
    bool hasStaleRam = false;
    {
        std::lock_guard<std::mutex> lock(ramMutex_);
        if (const auto it = ramCache_.find(ramKey); it != ramCache_.end()) {
            const auto ageSec =
                std::chrono::duration_cast<std::chrono::seconds>(
                    nowSteady - it->second.fetchedAt)
                    .count();
            if (ttlSeconds > 0 && ageSec >= 0 && ageSec < ttlSeconds) {
                outBody = it->second.body;
                return true;
            }
            staleRamBody = it->second.body;
            hasStaleRam = true;
        }
    }

    // 2. L2 Disk cache check
    const fs::path diskPath = fs::path(rootDir_) / safeNs / safeKey;
    bool diskExists = false;
    bool diskFresh = false;
    {
        std::error_code ec;
        if (fs::is_regular_file(diskPath, ec) && !ec) {
            diskExists = true;
            const auto mtime = fs::last_write_time(diskPath, ec);
            if (!ec && ttlSeconds > 0) {
                const auto nowFile = fs::file_time_type::clock::now();
                const auto ageSec =
                    std::chrono::duration_cast<std::chrono::seconds>(nowFile -
                                                                     mtime)
                        .count();
                if (ageSec >= 0 && ageSec < ttlSeconds) {
                    diskFresh = true;
                }
            }
        }
    }

    if (diskFresh) {
        std::string cached;
        if (readFileToString(diskPath, cached)) {
            {
                std::lock_guard<std::mutex> lock(ramMutex_);
                evictIfNeededLocked(nowSteady, ttlSeconds);
                ramCache_[ramKey] = RamEntry{cached, nowSteady};
            }
            outBody = std::move(cached);
            return true;
        }
    }

    // 3. L3 Network fetch
    std::string downloaded;
    long httpCode = 0;
    if (httpGetString(url, downloaded, httpCode) && !downloaded.empty()) {
        writeFileAtomic(diskPath, downloaded);
        {
            std::lock_guard<std::mutex> lock(ramMutex_);
            const auto nowInsert = std::chrono::steady_clock::now();
            evictIfNeededLocked(nowInsert, ttlSeconds);
            ramCache_[ramKey] = RamEntry{downloaded, nowInsert};
        }
        outBody = std::move(downloaded);
        return true;
    }

    // 4. Stale-while-revalidate fallback: return stale disk or RAM cache if present
    if (diskExists) {
        std::string staleDisk;
        if (readFileToString(diskPath, staleDisk)) {
            outBody = std::move(staleDisk);
            return true;
        }
    }
    if (hasStaleRam && !staleRamBody.empty()) {
        outBody = std::move(staleRamBody);
        return true;
    }

    return false;
}

bool fetchWithTTL(const std::string &ns, const std::string &key,
                  const std::string &url, int ttlSeconds,
                  std::string &outBody) {
    static DataCache defaultCache(".cache/data");
    return defaultCache.fetchWithTTL(ns, key, url, ttlSeconds, outBody);
}
