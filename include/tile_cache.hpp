#pragma once

#include "map_style.hpp"
#include "mvt.hpp"
#include "tile_geometry.hpp"
#include "tile_id.hpp"
#include "tile_source.hpp"

#include <atomic>
#include <condition_variable>
#include <deque>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_map>
#include <unordered_set>
#include <vector>

struct ReadyTile {
    TileId id;
    uint64_t styleVersion{1};
    BuiltTileGeometry geom;
    std::vector<MapLabel> labels;
};

// Async worker pool + L2 disk cache + RAM MVT cache.
// Performs ALL HTTP I/O, gzip, protobuf decoding, and earcut triangulation off the main thread.
class AsyncTileCache {
  public:
    AsyncTileCache(std::unique_ptr<TileSource> source,
                   const std::string &cacheDir, int numWorkers = 4);
    ~AsyncTileCache();

    AsyncTileCache(const AsyncTileCache &) = delete;
    AsyncTileCache &operator=(const AsyncTileCache &) = delete;

    // Updates active style for workers and bumps style version (triggers zero-network restyle).
    uint64_t setStyle(const MapStyle &style);

    // Enqueues tiles not already in-flight. Skips lock churn if request list is unchanged.
    void requestTiles(const std::vector<TileId> &wanted);

    // Drains up to maxCount fully built tiles ready for fast GPU upload.
    std::vector<ReadyTile> popReady(size_t maxCount);

  private:
    void workerLoop();
    bool readDiskCache(TileId id, std::vector<uint8_t> &out) const;
    void writeDiskCache(TileId id, const std::vector<uint8_t> &bytes) const;

    std::unique_ptr<TileSource> source_;
    std::string cacheDir_;

    std::mutex reqMutex_;
    std::condition_variable reqCv_;
    std::deque<TileId> pendingQueue_;
    std::unordered_set<TileId, TileIdHash> inFlight_;
    std::vector<TileId> lastRequested_;
    MapStyle activeStyle_;
    uint64_t styleVersion_{1};
    std::atomic<bool> stop_{false};

    // Deduplicate concurrent network/disk fetches of the same source tile (srcId)
    std::mutex srcInFlightMutex_;
    std::condition_variable srcInFlightCv_;
    std::unordered_set<TileId, TileIdHash> srcInFlight_;

    // Decoded MVT RAM cache so live restyling never re-reads disk or network
    std::mutex mvtCacheMutex_;
    std::unordered_map<TileId, std::shared_ptr<MvtTile>, TileIdHash> mvtCache_;
    std::deque<TileId> mvtCacheOrder_;

    std::mutex readyMutex_;
    std::deque<ReadyTile> readyQueue_;

    std::vector<std::thread> workers_;
};
