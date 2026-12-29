#pragma once

#include "dataset.hpp"

#include <string>
#include <vector>

// Live non-airport surface air temperature observations aggregated from free,
// no-API-key meteorological networks:
//   - GeoSphere Austria TAWES (10-min Alpine/Austrian stations, up to 3109m)
//   - MeteoSwiss SwissMetNet (10-min Swiss Alpine stations, up to 3580m)
//   - NOAA NDBC (global marine & coastal buoy/C-MAN stations)
// Cached on disk with 15-minute TTL under `<cacheDir>/synop/`.
// Supports historical time-series fetch for GeoSphere TAWES stations.
class SynopTempDataset : public IDataset {
  public:
    SynopTempDataset();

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

    // Human-readable breakdown of loaded sub-networks (e.g. "270 TAWES + 155 SMN + 610 NDBC").
    const std::string &sourceSummary() const { return sourceSummary_; }

  private:
    DatasetDisplayConfig cfg_;
    std::vector<DataPoint> points_;
    std::string sourceSummary_;
};
