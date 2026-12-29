#pragma once

#include <chrono>
#include <mutex>
#include <string>
#include <unordered_map>

// Multi-tier TTL HTTP + disk + RAM cache under `<rootDir>/<namespace>/<key>`.
// Uses libcurl with 5s connect / 15s total timeout, atomic `.tmp` -> rename
// writes, and stale-while-revalidate fallback when offline.
class DataCache {
  public:
    explicit DataCache(std::string rootDir = ".cache/data");

    // Fetches `url` with a TTL of `ttlSeconds`.
    // 1. Returns L1 RAM cache if fresh.
    // 2. Returns L2 disk cache if present and younger than `ttlSeconds`.
    // 3. Otherwise fetches over HTTP via libcurl and atomically updates disk + RAM.
    // 4. Stale-while-revalidate fallback: if HTTP fails, returns expired disk/RAM
    //    cache if available.
    bool fetchWithTTL(const std::string &ns, const std::string &key,
                      const std::string &url, int ttlSeconds,
                      std::string &outBody);

    const std::string &rootDir() const { return rootDir_; }

  private:
    struct RamEntry {
        std::string body;
        std::chrono::steady_clock::time_point fetchedAt;
    };

    static constexpr size_t kMaxRamEntries = 256;
    void evictIfNeededLocked(std::chrono::steady_clock::time_point nowSteady,
                             int ttlSeconds);

    std::string rootDir_;
    std::mutex ramMutex_;
    std::unordered_map<std::string, RamEntry> ramCache_;
};

// Convenience free function backed by a process-wide DataCache at `.cache/data`.
bool fetchWithTTL(const std::string &ns, const std::string &key,
                  const std::string &url, int ttlSeconds,
                  std::string &outBody);
