#pragma once

#include "kriging.hpp"
#include "station_provider.hpp"

#include <cstdint>
#include <functional>
#include <mutex>
#include <string>
#include <unordered_map>
#include <vector>

struct CatalogEntry {
    std::string stationId;
    std::string providerName;
    double latDeg{0.0};
    double lonDeg{0.0};
    double elevationM{0.0};
    VarMask reportedVars{VarMask::None};
    int64_t lastActiveUtc{0};
    QualityTier qualityTier{QualityTier::OfficialNMHS};
};

// Disk-cached station metadata catalog indexed on S^2 via SphereKDTree.
// Supports angular-sector-diverse K-NN queries and automatic backfill when
// selected stations fail or return stale/NaN observations.
class StationCatalog {
  public:
    void clear();
    void upsertEntries(const std::vector<CatalogEntry> &entries);
    void rebuildIndex();

    size_t size() const;

    bool saveToDisk(const std::string &path) const;
    bool loadFromDisk(const std::string &path, int maxAgeSec = 24 * 3600);

    // Queries up to `k` active stations reporting `var` within `maxRadiusKm`,
    // enforcing 4-quadrant (or 8-sector when k >= 8) angular diversity around
    // (latDeg, lonDeg) before filling remaining slots by ascending distance.
    std::vector<CatalogEntry> queryDiverseKnn(double latDeg, double lonDeg,
                                              WeatherVar var, int k,
                                              double maxRadiusKm = 1500.0,
                                              int64_t minActiveUtc = 0) const;

    using FetchBatchFn = std::function<bool(const std::vector<CatalogEntry> &,
                                            std::vector<StationObs> &)>;

    // Fetches observations for up to `k` diverse stations, automatically
    // backfilling from next-nearest unused candidates if any return stale/NaN/empty.
    bool fetchWithBackfill(double latDeg, double lonDeg, WeatherVar var, int k,
                           double maxRadiusKm, int64_t minActiveUtc,
                           const FetchBatchFn &fetchFn,
                           std::vector<StationObs> &outObs) const;

  private:
    static int angularSector(double targetLatDeg, double targetLonDeg,
                             double candLatDeg, double candLonDeg,
                             int numSectors);

    mutable std::mutex mutex_;
    std::vector<CatalogEntry> entries_;
    std::unordered_map<std::string, size_t> idToIndex_;
    SphereKDTree kdTree_;
    bool indexBuilt_{false};
};
