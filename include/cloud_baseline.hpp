#pragma once

#include "dataset.hpp"

#include <atomic>
#include <cstdint>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <vector>

struct CloudSample {
    double total{0.0}; // [0, 1]
    double low{0.0};   // [0, 1] (< 3 km)
    double mid{0.0};   // [0, 1] (3-8 km)
    double high{0.0};  // [0, 1] (> 8 km)
    bool valid{false};
};

// Keyless Tier-2 3-layer NWP cloud cover baseline backed by Open-Meteo
// (global 5-deg forecast grid + 12x12 regional viewport refinement + ERA5
// historical archive). Thread-safe for concurrent sample() calls.
class CloudBaseline {
  public:
    static constexpr int kGlobalLon = 36; // -180 to +170 step 10 deg
    static constexpr int kGlobalLat = 18; // +85 to -85 step 10 deg
    static constexpr int kLocalDim = 12;  // 12x12 regional patch (144 pts = 1 req)

    explicit CloudBaseline(std::string cacheDir = ".cache/baselines/clouds");
    ~CloudBaseline();

    CloudBaseline(const CloudBaseline &) = delete;
    CloudBaseline &operator=(const CloudBaseline &) = delete;

    // Triggers non-blocking background refresh of the global 5-deg grid.
    void refreshGlobalAsync(bool forceRefresh = false);

    // Triggers non-blocking background fetch of a 12x12 regional patch.
    void refreshViewportAsync(double minLat, double maxLat, double minLon,
                              double maxLon);

    // Thread-safe synchronous fetch/update of the regional patch. Returns true
    // immediately if the current valid patch already covers the requested bounds
    // and is fresh.
    bool refreshLocalPatchSync(double minLat, double maxLat, double minLon,
                               double maxLon);

    // Clears the regional patch (e.g. when zooming back out to globe view).
    void clearLocalPatch();

    // Thread-safe bilinear + linear-time sample at (latDeg, lonDeg, timestampSec).
    // Checks local regional patch first, then falls back to global grid.
    CloudSample sample(double latDeg, double lonDeg, int64_t timestampSec) const;

    // Synchronous historical ERA5 cloud-cover lookup for a single point/time-range
    // (cached to disk). Used by baseline_audit and historical exports.
    bool fetchHistoricalSeries(double latDeg, double lonDeg, int64_t startUtc,
                               int64_t endUtc, int64_t &outStartHourUtc,
                               std::vector<CloudSample> &outHourly) const;

    CloudSample sampleHistorical(double latDeg, double lonDeg,
                                 int64_t timestampSec) const;

    uint64_t version() const {
        return version_.load(std::memory_order_acquire);
    }
    bool hasGlobalData() const {
        return hasGlobal_.load(std::memory_order_acquire);
    }
    std::string statusSummary() const;

  private:
    struct GlobalGrid {
        int64_t startHourUtc{0};
        int numHours{0};
        // Layout: [hour * kGlobalLat * kGlobalLon + latIdx * kGlobalLon + lonIdx]
        std::vector<float> total;
        std::vector<float> low;
        std::vector<float> mid;
        std::vector<float> high;
        bool valid{false};
    };

    struct LocalPatch {
        double minLat{0.0};
        double maxLat{0.0};
        double minLon{0.0};
        double maxLon{0.0};
        int64_t startHourUtc{0};
        int64_t fetchedAtSec{0};
        int numHours{0};
        std::vector<float> total;
        std::vector<float> low;
        std::vector<float> mid;
        std::vector<float> high;
        bool valid{false};
    };

    bool fetchAndInstallLocalPatch(double minLat, double maxLat, double nMinLon,
                                   double lonSpan, const std::string &key);

    std::string cacheDir_;
    mutable std::mutex dataMutex_;
    std::shared_ptr<const GlobalGrid> globalGrid_;
    std::shared_ptr<const LocalPatch> localPatch_;
    std::string status_{"Cloud baseline: idle"};

    bool loadGlobalBinaryCache();
    bool saveGlobalBinaryCache(const GlobalGrid &grid) const;

    std::atomic<uint64_t> version_{0};
    std::atomic<bool> hasGlobal_{false};
    std::atomic<bool> globalFetching_{false};
    std::atomic<bool> localFetching_{false};
    std::atomic<bool> stop_{false};

    std::mutex vpMutex_;
    std::string lastVpKey_;

    std::mutex workerMutex_;
    std::thread globalWorker_;
    std::thread localWorker_;
};

// Lightweight baseline-only IDataset for the "Clouds" section.
class CloudDataset final : public IDataset {
  public:
    explicit CloudDataset(std::shared_ptr<CloudBaseline> cloud);

    const DatasetDisplayConfig &displayConfig() const override { return cfg_; }
    bool fetchOrUpdate(const std::string &cacheDir) override;
    const std::vector<DataPoint> &points() const override { return emptyPts_; }

  private:
    std::shared_ptr<CloudBaseline> cloud_;
    DatasetDisplayConfig cfg_;
    std::vector<DataPoint> emptyPts_;
};
