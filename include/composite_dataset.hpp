#pragma once

#include "dataset.hpp"

#include <memory>
#include <mutex>
#include <string>
#include <unordered_map>
#include <vector>

// Fuses multiple IDataset sources (e.g. METAR + SYNOP) into a single unified
// dataset, deduplicating stations within `dedupRadiusKm` (default 2 km, keeping
// the fresher/primary observation) and routing fetchStationHistory() calls back
// to each station's owning child dataset.
class CompositeDataset : public IDataset {
  public:
    CompositeDataset(DatasetDisplayConfig cfg,
                     std::vector<std::unique_ptr<IDataset>> children,
                     double dedupRadiusKm = 2.0);

    // Optional overload specifying short human-readable labels per child
    // (e.g. {"METAR", "SYNOP"}) for sourceSummary().
    CompositeDataset(DatasetDisplayConfig cfg,
                     std::vector<std::unique_ptr<IDataset>> children,
                     std::vector<std::string> childLabels,
                     double dedupRadiusKm = 2.0);

    const DatasetDisplayConfig &displayConfig() const override { return cfg_; }
    bool fetchOrUpdate(const std::string &cacheDir) override;
    const std::vector<DataPoint> &points() const override { return points_; }
    bool supportsHistory() const override;

    bool fetchStationHistory(
        const std::vector<std::string> &stationIds,
        int64_t startUtc,
        int64_t endUtc,
        const std::string &cacheDir,
        std::vector<DataPoint> &outHistory,
        std::function<void(float)> progressCb = nullptr) override;

    bool supportsViewportRefinement() const override;

    bool fetchViewportGrid(double minLat, double maxLat,
                           double minLon, double maxLon,
                           const std::string &cacheDir,
                           std::vector<DataPoint> &outPoints) override;

    // Human-readable source breakdown, e.g. "5137 METAR + 1045 SYNOP".
    const std::string &sourceSummary() const { return sourceSummary_; }

  private:
    DatasetDisplayConfig cfg_;
    std::vector<std::unique_ptr<IDataset>> children_;
    std::vector<std::string> childLabels_;
    double dedupRadiusKm_{2.0};

    std::vector<DataPoint> points_;
    mutable std::mutex ownerMutex_;
    std::unordered_map<std::string, size_t> stationOwner_;
    std::string sourceSummary_;
};
