#pragma once

#include "dataset.hpp"

#include <mutex>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

// NOAA NCEI Global Historical Climatology Network hourly (GHCNh) dataset:
//   - Indexes the ~38,000+ global station catalog (`ghcnh-station-list.txt`,
//     cached 7 days under `<cacheDir>/ghcnh/`) for instant startup.
//   - Supports viewport-adaptive dense station fetching via `fetchViewportGrid()`
//     using parallel 8-thread HTTP Range tail requests (cached 2h under
//     `<cacheDir>/ghcnh/psv/`).
//   - Supports full multi-year hourly history via `fetchStationHistory()`.
class NoaaGhcnhDataset : public IDataset {
  public:
    NoaaGhcnhDataset();

    const DatasetDisplayConfig &displayConfig() const override { return cfg_; }
    bool fetchOrUpdate(const std::string &cacheDir) override;
    const std::vector<DataPoint> &points() const override { return points_; }
    bool supportsHistory() const override { return true; }

    bool fetchStationHistory(
        const std::vector<std::string> &stationIds,
        int64_t startUtc,
        int64_t endUtc,
        const std::string &cacheDir,
        std::vector<DataPoint> &outHistory,
        std::function<void(float)> progressCb = nullptr) override;

    bool supportsViewportRefinement() const override { return true; }

    bool fetchViewportGrid(double minLat, double maxLat,
                           double minLon, double maxLon,
                           const std::string &cacheDir,
                           std::vector<DataPoint> &outPoints) override;

    // Total number of global stations indexed from `ghcnh-station-list.txt`.
    size_t catalogSize() const;

    // Counts indexed catalog stations inside a lat/lon bounding box.
    size_t countCatalogInBounds(double minLat, double maxLat,
                                double minLon, double maxLon) const;

  private:
    struct CatalogStation {
        std::string id;
        double latDeg{0.0};
        double lonDeg{0.0};
        double elevationM{0.0};
        int priority{0}; // higher = more likely to be currently active
    };

    bool ensureCatalogLoaded(const std::string &cacheDir);

    DatasetDisplayConfig cfg_;
    std::vector<DataPoint> points_;

    mutable std::mutex catalogMutex_;
    std::vector<CatalogStation> catalog_;
    std::unordered_map<std::string, size_t> catalogById_;
    std::unordered_set<std::string> missingCurrentYear_;
};
