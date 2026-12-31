#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <list>
#include <mutex>
#include <unordered_map>

// DEM-derived microclimate terrain features at a geographic location:
// - tpiKm: Topographic Position Index z0 - mean_ring(R ~ 2 km) in kilometers
//          (< 0 valley cold-air pool, > 0 ridge/crest, 0 flat/missing DEM).
// - upwindShelterRad: 8-sector (45 deg bins, 0=N, 1=NE, ..., 7=NW) maximum
//          signed horizon elevation angle in [-0.5, 0.5] rad over
//          r in {500, 1000, 2000, 3000} m (> 0 sheltered, < 0 exposed).
// - isoExposureRad: isotropic openness = -mean(upwindShelterRad) in
//          [-0.5, 0.5] rad (> 0 exposed ridge, < 0 sheltered valley).
struct DemTerrainFeatures {
    double tpiKm{0.0};
    std::array<double, 8> upwindShelterRad{};
    double isoExposureRad{0.0};
    bool valid{false};
};

// Compute DemTerrainFeatures from any elevation sampler returning meters.
// Suitable for both ElevationService::sampleDetailed() and offline analytic
// synthetic terrain unit tests.
DemTerrainFeatures computeTerrainFeaturesFromSampler(
    double latDeg, double lonDeg,
    const std::function<double(double, double)> &sampleElevM);

// Evaluate directional upwind terrain exposure in radians [-0.5, 0.5] for a
// meteorological wind direction `windFromDeg` (degrees clockwise from North,
// direction wind is blowing FROM). Positive = exposed ridge/windward;
// negative = sheltered valley/leeward.
// Falls back to features.isoExposureRad when windFromDeg is non-finite.
double directionalExposureRad(const DemTerrainFeatures &features,
                              double windFromDeg);

// Thread-safe O(1) LRU cache for DemTerrainFeatures keyed by ~100 m quantized
// (lat, lon) and DEM zoom level.
class DemCovariateCache {
  public:
    explicit DemCovariateCache(size_t maxEntries = 4096);

    DemTerrainFeatures getOrCompute(
        double latDeg, double lonDeg, uint8_t zoom,
        const std::function<DemTerrainFeatures()> &computeFn);

    void clear();
    size_t size() const;

  private:
    struct Entry {
        DemTerrainFeatures features;
        std::list<uint64_t>::iterator lruIt;
    };

    static uint64_t quantizeKey(double latDeg, double lonDeg, uint8_t zoom);

    size_t maxEntries_;
    mutable std::mutex mutex_;
    std::unordered_map<uint64_t, Entry> cache_;
    std::list<uint64_t> lru_;
};
