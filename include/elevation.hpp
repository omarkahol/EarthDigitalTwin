#pragma once

#include "dem_covariates.hpp"

#include <atomic>
#include <cstdint>
#include <list>
#include <memory>
#include <mutex>
#include <shared_mutex>
#include <string>
#include <unordered_map>
#include <vector>

// Fetches, caches, and samples AWS Terrarium DEM PNG tiles:
//   https://s3.amazonaws.com/elevation-tiles-prod/terrarium/{z}/{x}/{y}.png
// Cached on disk under `<cacheDir>/terrarium/{z}/{x}/{y}.png`.
// Decode formula: elevMeters = (R * 256.0 + G + B / 256.0) - 32768.0.
class ElevationService {
  public:
    explicit ElevationService(std::string cacheDir = ".cache/tiles");

    // Fetches/caches and decodes all z=2 global tiles (4x4 = 16 tiles) into RAM
    // for fast, lock-free-read/thread-safe sampleGlobal() queries.
    // Returns the number of tiles loaded (0..16).
    int preloadGlobal();

    // True if preloadGlobal() has loaded at least one z=2 tile.
    bool isGlobalReady() const;

    // Fast thread-safe elevation lookup (meters) using bilinear interpolation
    // over the preloaded z=2 global DEM tiles (seamless across tile boundaries).
    // Returns 0.0 if global tiles are not loaded.
    double sampleGlobal(double latDeg, double lonDeg) const;

    // Detailed thread-safe elevation lookup (meters) using on-demand cached
    // Terrarium tiles (default z=8 for sharp mountain relief), falling back to
    // sampleGlobal() if the detailed tile cannot be fetched or decoded.
    double sampleDetailed(double latDeg, double lonDeg, uint8_t zoom = 8);

    // Cached DEM-derived microclimate terrain features (TPI at R ~ 2 km and
    // 8-sector directional upwind sheltering) at default z=10 (~100 m/px).
    DemTerrainFeatures sampleTerrainFeatures(double latDeg, double lonDeg,
                                             uint8_t zoom = 10);

    static double metersPerPixelAtZoom(uint8_t zoom, double latDeg);
    static uint8_t zoomForResolutionMeters(double targetMeters, double latDeg,
                                           uint8_t minZoom = 8,
                                           uint8_t maxZoom = 14);

    const std::string &cacheDir() const { return cacheDir_; }

  private:
    struct DecodedTile {
        int width{0};
        int height{0};
        std::vector<float> elevations; // width * height, row-major
        bool valid() const {
            return width > 0 && height > 0 &&
                   elevations.size() == static_cast<size_t>(width) * height;
        }
    };

    static uint64_t tileKey(uint8_t z, uint32_t x, uint32_t y) {
        return (static_cast<uint64_t>(z) << 56) |
               (static_cast<uint64_t>(x) << 28) |
               static_cast<uint64_t>(y);
    }

    bool loadOrFetchTile(uint8_t z, uint32_t x, uint32_t y,
                         DecodedTile &outTile) const;
    std::shared_ptr<const DecodedTile> fetchOrGetDetailTile(uint8_t z,
                                                            uint32_t tx,
                                                            uint32_t ty);
    static double sampleTileBilinear(const DecodedTile &tile, double fracX,
                                     double fracY);

    std::string cacheDir_;

    // Global z=2 (4x4 = 16 tiles), written in preloadGlobal(), read concurrently
    mutable std::shared_mutex globalMutex_;
    std::vector<DecodedTile> globalTiles_; // size 16 when initialized
    std::atomic<bool> globalReady_{false};

    // On-demand detailed tile RAM cache (e.g. z=8), zero-copy + O(1) LRU
    struct DetailCacheEntry {
        std::shared_ptr<const DecodedTile> tile;
        std::list<uint64_t>::iterator lruIt;
    };
    mutable std::mutex detailMutex_;
    std::unordered_map<uint64_t, DetailCacheEntry> detailCache_;
    std::list<uint64_t> detailLru_;
    static constexpr size_t kMaxDetailTilesInRam = 1024;

    DemCovariateCache terrainFeatureCache_{4096};
};
