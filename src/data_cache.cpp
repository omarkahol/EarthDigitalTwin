#include "data_cache.hpp"
#include "http_utils.hpp"

#include <atomic>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <utility>

namespace fs = std::filesystem;

namespace {

bool httpGetString(const std::string &url, std::string &outBody,
                   long &httpCode) {
    int retryAfter = 0;
    return http_utils::httpGetWithStatus(url, outBody, httpCode, retryAfter,
                                         15L, true);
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
    return http_utils::writeFileStringAtomic(path.string(), data);
}

} // namespace

DataCache::DataCache(std::string rootDir) : rootDir_(std::move(rootDir)) {}

void DataCache::evictIfNeededLocked(
    std::chrono::steady_clock::time_point nowSteady) {
    if (ramCache_.size() < kMaxRamEntries) return;
    // First pass: drop entries expired against their own TTL.
    for (auto it = ramCache_.begin(); it != ramCache_.end();) {
        const int entryTtl = it->second.ttlSeconds;
        if (entryTtl > 0) {
            const auto ageSec =
                std::chrono::duration_cast<std::chrono::seconds>(
                    nowSteady - it->second.fetchedAt)
                    .count();
            if (ageSec < 0 || ageSec >= entryTtl) {
                it = ramCache_.erase(it);
                continue;
            }
        }
        ++it;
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
                evictIfNeededLocked(nowSteady);
                ramCache_[ramKey] = RamEntry{cached, nowSteady, ttlSeconds};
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
            evictIfNeededLocked(nowInsert);
            ramCache_[ramKey] = RamEntry{downloaded, nowInsert, ttlSeconds};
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
