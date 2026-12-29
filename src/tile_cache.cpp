#include "tile_cache.hpp"

#include <filesystem>
#include <fstream>

namespace fs = std::filesystem;

namespace {
constexpr size_t kMaxRamMvtTiles = 320;
} // namespace

AsyncTileCache::AsyncTileCache(std::unique_ptr<TileSource> source,
                               const std::string &cacheDir, int numWorkers)
    : source_(std::move(source)), cacheDir_(cacheDir) {
    workers_.reserve(static_cast<size_t>(numWorkers));
    for (int i = 0; i < numWorkers; ++i) {
        workers_.emplace_back(&AsyncTileCache::workerLoop, this);
    }
}

AsyncTileCache::~AsyncTileCache() {
    stop_.store(true);
    reqCv_.notify_all();
    for (auto &t : workers_) {
        if (t.joinable()) t.join();
    }
}

uint64_t AsyncTileCache::setStyle(const MapStyle &style) {
    uint64_t newVer = 0;
    {
        std::lock_guard<std::mutex> lock(reqMutex_);
        activeStyle_ = style;
        newVer = ++styleVersion_;
        lastRequested_.clear(); // Force next requestTiles() to enqueue
    }
    {
        std::lock_guard<std::mutex> lock(readyMutex_);
        readyQueue_.clear(); // Drop stale-style builds
    }
    return newVer;
}

void AsyncTileCache::requestTiles(const std::vector<TileId> &wanted) {
    std::lock_guard<std::mutex> lock(reqMutex_);
    if (wanted == lastRequested_) {
        return; // Avoid per-frame queue churn when camera is steady
    }
    lastRequested_ = wanted;

    pendingQueue_.clear();
    for (const TileId &id : wanted) {
        if (inFlight_.find(id) == inFlight_.end()) {
            pendingQueue_.push_back(id);
        }
    }
    if (!pendingQueue_.empty()) {
        reqCv_.notify_all();
    }
}

std::vector<ReadyTile> AsyncTileCache::popReady(size_t maxCount) {
    std::vector<ReadyTile> out;
    std::lock_guard<std::mutex> lock(readyMutex_);
    while (!readyQueue_.empty() && out.size() < maxCount) {
        out.push_back(std::move(readyQueue_.front()));
        readyQueue_.pop_front();
    }
    return out;
}

bool AsyncTileCache::readDiskCache(TileId id, std::vector<uint8_t> &out) const {
    const fs::path p = fs::path(cacheDir_) / source_->cacheNamespace() /
                       std::to_string(id.z) / std::to_string(id.x) /
                       (std::to_string(id.y) + ".pbf");
    std::ifstream in(p, std::ios::binary | std::ios::ate);
    if (!in) return false;
    const auto sz = in.tellg();
    if (sz < 0) return false;
    out.resize(static_cast<size_t>(sz));
    in.seekg(0, std::ios::beg);
    if (sz > 0) {
        in.read(reinterpret_cast<char *>(out.data()), sz);
    }
    return static_cast<bool>(in);
}

void AsyncTileCache::writeDiskCache(TileId id,
                                    const std::vector<uint8_t> &bytes) const {
    const fs::path p = fs::path(cacheDir_) / source_->cacheNamespace() /
                       std::to_string(id.z) / std::to_string(id.x) /
                       (std::to_string(id.y) + ".pbf");
    std::error_code ec;
    fs::create_directories(p.parent_path(), ec);
    const fs::path tmp = p.string() + ".tmp";
    std::ofstream out(tmp, std::ios::binary | std::ios::trunc);
    if (!out) return;
    if (!bytes.empty()) {
        out.write(reinterpret_cast<const char *>(bytes.data()),
                  static_cast<std::streamsize>(bytes.size()));
    }
    out.close();
    fs::rename(tmp, p, ec);
}

void AsyncTileCache::workerLoop() {
    while (true) {
        TileId id{};
        MapStyle styleSnapshot;
        uint64_t verSnapshot = 0;

        {
            std::unique_lock<std::mutex> lock(reqMutex_);
            reqCv_.wait(lock, [&]() {
                return stop_.load() || !pendingQueue_.empty();
            });
            if (stop_.load()) return;

            bool found = false;
            while (!pendingQueue_.empty()) {
                id = pendingQueue_.front();
                pendingQueue_.pop_front();
                if (inFlight_.insert(id).second) {
                    found = true;
                    break;
                }
            }
            if (!found) continue;
            styleSnapshot = activeStyle_;
            verSnapshot = styleVersion_;
        }

        // Overzoom tiles (z > 14) reuse the cached z=14 source MvtTile — zero extra network I/O!
        TileId srcId = id;
        if (srcId.z > kMaxSourceTileZoom) {
            const uint8_t shift = srcId.z - kMaxSourceTileZoom;
            srcId = {kMaxSourceTileZoom, srcId.x >> shift, srcId.y >> shift};
        }

        // 1. Check RAM MVT cache first (instant on overzoom & live theme/layer toggle!)
        std::shared_ptr<MvtTile> mvt;
        {
            std::lock_guard<std::mutex> lock(mvtCacheMutex_);
            if (const auto it = mvtCache_.find(srcId); it != mvtCache_.end()) {
                mvt = it->second;
            }
        }

        // 2. Otherwise check disk cache, then network
        if (!mvt) {
            std::vector<uint8_t> raw;
            bool ok = readDiskCache(srcId, raw);
            if (!ok) {
                ok = source_->fetchTile(srcId, raw);
                if (ok) {
                    writeDiskCache(srcId, raw);
                }
            }

            if (ok) {
                auto decoded = std::make_shared<MvtTile>();
                if (decodeMvtTile(raw.data(), raw.size(), *decoded)) {
                    mvt = std::move(decoded);
                    std::lock_guard<std::mutex> lock(mvtCacheMutex_);
                    if (mvtCache_.find(srcId) == mvtCache_.end()) {
                        mvtCache_[srcId] = mvt;
                        mvtCacheOrder_.push_back(srcId);
                        while (mvtCacheOrder_.size() > kMaxRamMvtTiles) {
                            const TileId oldest = mvtCacheOrder_.front();
                            mvtCacheOrder_.pop_front();
                            if (oldest.z > 1) mvtCache_.erase(oldest);
                        }
                    }
                }
            }
        }

        // 3. Heavy earcut triangulation + polyline expansion happens HERE (off main thread!)
        if (mvt) {
            ReadyTile ready;
            ready.id = id;
            ready.styleVersion = verSnapshot;
            ready.geom = buildTileGeometry(id, *mvt, styleSnapshot);
            ready.labels = extractTileLabels(id, *mvt);

            std::lock_guard<std::mutex> lock(readyMutex_);
            readyQueue_.push_back(std::move(ready));
        }

        {
            std::lock_guard<std::mutex> lock(reqMutex_);
            inFlight_.erase(id);
        }
    }
}
