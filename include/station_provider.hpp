#pragma once

#include "dataset.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <functional>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

enum class WeatherVar {
    Temperature,
    SolarGhi,
    WindSpeed,
    Pressure,
    Humidity,
    Precip
};
inline constexpr size_t kWeatherVarCount = 6;

enum class VarMask : uint16_t {
    None = 0,
    Temp = 1u << 0,
    SolarGhi = 1u << 1,
    Wind = 1u << 2,
    Humidity = 1u << 3,
    Pressure = 1u << 4,
    Precip = 1u << 5,
    Snow = 1u << 6
};

inline constexpr VarMask operator|(VarMask a, VarMask b) {
    return static_cast<VarMask>(static_cast<uint16_t>(a) |
                                static_cast<uint16_t>(b));
}
inline constexpr VarMask operator&(VarMask a, VarMask b) {
    return static_cast<VarMask>(static_cast<uint16_t>(a) &
                                static_cast<uint16_t>(b));
}
inline bool hasVar(VarMask mask, WeatherVar var) {
    switch (var) {
    case WeatherVar::Temperature:
        return (mask & VarMask::Temp) != VarMask::None;
    case WeatherVar::SolarGhi:
        return (mask & VarMask::SolarGhi) != VarMask::None;
    case WeatherVar::WindSpeed:
        return (mask & VarMask::Wind) != VarMask::None;
    case WeatherVar::Pressure:
        return (mask & VarMask::Pressure) != VarMask::None;
    case WeatherVar::Humidity:
        return (mask & VarMask::Humidity) != VarMask::None;
    case WeatherVar::Precip:
        return (mask & VarMask::Precip) != VarMask::None;
    }
    return false;
}

enum class ProviderTier : uint8_t {
    StartupBackbone = 0,
    RegionalLazy = 1,
    DenseZoomGated = 2
};

enum class QualityTier : uint8_t {
    CitizenIoT = 0,
    OfficialAviation = 1,
    OfficialNMHS = 2,
    ReferencePyranometer = 3
};

enum class FetchMode : uint8_t {
    BulkSnapshot = 0,
    StationCatalog = 1
};

enum class SolarUnit : uint8_t {
    Wm2 = 0,
    KwhM2 = 1,
    KjM2 = 2,
    MjM2 = 3
};

// Normalizes raw solar irradiance to W/m^2 clamped in [0, 1600] and shifts
// interval-integrated end timestamps to interval midpoint UTC.
inline bool normalizeSolarWm2(double rawVal, SolarUnit unit, int intervalSec,
                              int64_t endTimestampSec, double &outWm2,
                              int64_t &outMidpointSec) {
    if (!std::isfinite(rawVal)) return false;
    const int safeInterval = std::max(1, intervalSec);
    double wm2 = rawVal;
    switch (unit) {
    case SolarUnit::Wm2:
        wm2 = rawVal;
        break;
    case SolarUnit::KwhM2:
        wm2 = rawVal * (3600000.0 / static_cast<double>(safeInterval));
        break;
    case SolarUnit::KjM2:
        wm2 = rawVal * (1000.0 / static_cast<double>(safeInterval));
        break;
    case SolarUnit::MjM2:
        wm2 = rawVal * (1000000.0 / static_cast<double>(safeInterval));
        break;
    }
    if (!std::isfinite(wm2) || wm2 < -5.0 || wm2 > 2000.0) return false;
    outWm2 = std::clamp(wm2, 0.0, 1600.0);
    outMidpointSec = (intervalSec >= 600 ||
                      (unit != SolarUnit::Wm2 && intervalSec > 0))
                         ? (endTimestampSec - static_cast<int64_t>(safeInterval / 2))
                         : endTimestampSec;
    return true;
}

struct GeoBounds {
    double minLat{-90.0};
    double maxLat{90.0};
    double minLon{-180.0};
    double maxLon{180.0};

    bool intersects(const GeoBounds &o) const {
        return !(maxLat < o.minLat || minLat > o.maxLat ||
                 maxLon < o.minLon || minLon > o.maxLon);
    }

    double maxSpanDeg() const {
        return std::max(maxLat - minLat, maxLon - minLon);
    }

    GeoBounds paddedByKm(double padKm) const {
        if (padKm <= 0.0) return *this;
        const double midLat = std::clamp(0.5 * (minLat + maxLat), -85.0, 85.0);
        const double cosLat = std::max(0.15, std::cos(midLat * 3.14159265358979323846 / 180.0));
        const double dLat = padKm / 111.0;
        const double dLon = padKm / (111.0 * cosLat);
        return GeoBounds{
            std::max(-90.0, minLat - dLat),
            std::min(90.0, maxLat + dLat),
            std::max(-180.0, minLon - dLon),
            std::min(180.0, maxLon + dLon),
        };
    }
};

struct StationObs {
    std::string stationId;
    double latDeg{0.0};
    double lonDeg{0.0};
    double elevationM{0.0};
    bool hasElevation{false};
    int64_t timestampSec{0};
    int64_t tempTimestampSec{0};
    int64_t solarTimestampSec{0};
    int64_t windTimestampSec{0};
    std::optional<double> tempC;
    std::optional<double> solarWm2;
    std::optional<double> windSpeedMs;
    std::optional<double> windDirDeg;
    std::optional<double> humidityPct;
    std::optional<double> dewPointC;
    std::optional<double> pressureHpa;
    uint8_t pressureRef{0}; // 0=Unknown, 1=Mslp, 2=Station, 3=AltimeterQnh
    std::optional<double> precipMmH;
    std::optional<double> snowCm;
    QualityTier qualityTier{QualityTier::OfficialNMHS};
    double noiseVar{0.0};

    bool hasKnownElevation() const {
        return hasElevation ||
               (std::isfinite(elevationM) && std::abs(elevationM) > 1e-3);
    }
};

class IStationProvider {
  public:
    virtual ~IStationProvider() = default;

    virtual std::string name() const = 0;
    virtual GeoBounds bounds() const = 0;
    virtual bool isGlobal() const { return false; }

    virtual VarMask supportedVars() const {
        return VarMask::Temp | VarMask::Wind;
    }
    virtual ProviderTier providerTier() const {
        return isGlobal() ? ProviderTier::StartupBackbone
                          : ProviderTier::RegionalLazy;
    }
    virtual QualityTier qualityTier() const {
        return QualityTier::OfficialNMHS;
    }
    virtual FetchMode fetchMode() const { return FetchMode::BulkSnapshot; }
    virtual double maxViewportSpanDeg() const { return 180.0; }
    // Maximum acceptable observation age (seconds) for live pool ingestion.
    // Default 12h for real-time feeds; lagging archives (e.g. GHCNh) override.
    virtual int64_t maxObsAgeSec() const { return 12 * 3600; }

    // True when this provider implements historical time-series retrieval
    // for `var` via fetchHistory().
    virtual bool supportsHistory(WeatherVar) const { return false; }

    virtual double defaultNoiseStd(WeatherVar var) const {
        const QualityTier qt = qualityTier();
        switch (var) {
        case WeatherVar::Temperature:
            switch (qt) {
            case QualityTier::ReferencePyranometer: return 0.3;
            case QualityTier::OfficialNMHS: return 0.5;
            case QualityTier::OfficialAviation: return 0.8;
            case QualityTier::CitizenIoT: return 2.5;
            }
            break;
        case WeatherVar::SolarGhi:
            switch (qt) {
            case QualityTier::ReferencePyranometer: return 10.0;
            case QualityTier::OfficialNMHS: return 25.0;
            case QualityTier::OfficialAviation: return 35.0;
            case QualityTier::CitizenIoT: return 80.0;
            }
            break;
        case WeatherVar::WindSpeed:
            switch (qt) {
            case QualityTier::ReferencePyranometer: return 0.3;
            case QualityTier::OfficialNMHS: return 0.5;
            case QualityTier::OfficialAviation: return 0.8;
            case QualityTier::CitizenIoT: return 1.5;
            }
            break;
        case WeatherVar::Pressure:
            switch (qt) {
            case QualityTier::ReferencePyranometer: return 0.3;
            case QualityTier::OfficialNMHS: return 0.3;
            case QualityTier::OfficialAviation: return 0.5;
            case QualityTier::CitizenIoT: return 2.5;
            }
            break;
        case WeatherVar::Humidity:
            switch (qt) {
            case QualityTier::ReferencePyranometer: return 2.0;
            case QualityTier::OfficialNMHS: return 3.0;
            case QualityTier::OfficialAviation: return 4.0;
            case QualityTier::CitizenIoT: return 8.0;
            }
            break;
        case WeatherVar::Precip:
            switch (qt) {
            case QualityTier::ReferencePyranometer: return 0.2;
            case QualityTier::OfficialNMHS: return 0.3;
            case QualityTier::OfficialAviation: return 0.4;
            case QualityTier::CitizenIoT: return 0.8;
            }
            break;
        }
        return 0.5;
    }

    // Fetches the provider's latest observations into `out` (15-min disk cache).
    virtual bool fetchLatest(const std::string &cacheDir,
                             std::vector<StationObs> &out) = 0;

    // Optional viewport-adaptive fetch for dense/on-demand providers (e.g. GHCNh, BrightSky).
    virtual bool fetchViewport(const GeoBounds &vp,
                               const std::string &cacheDir,
                               std::vector<StationObs> &out) {
        (void)vp;
        (void)cacheDir;
        (void)out;
        return false;
    }

    // Optional historical station time-series fetch for a requested variable.
    // Canonical output units for DataPoint::value:
    //   Temperature: deg C
    //   SolarGhi:    W/m^2 (interval-integrated feeds normalized at midpoint)
    //   WindSpeed:   m/s
    //   Pressure:    hPa MSLP (station-pressure feeds must be reduced to MSLP)
    //   Humidity:    Td in deg C (RH%-only feeds must convert using co-located T)
    //   Precip:      mm/h
    virtual bool fetchHistory(
        const std::vector<std::string> &stationIds,
        WeatherVar var,
        int64_t startUtc,
        int64_t endUtc,
        const std::string &cacheDir,
        std::vector<DataPoint> &out,
        std::function<void(float)> progressCb = nullptr) {
        (void)stationIds;
        (void)var;
        (void)startUtc;
        (void)endUtc;
        (void)cacheDir;
        (void)out;
        (void)progressCb;
        return false;
    }
};

struct PoolWindObs {
    double latDeg{0.0};
    double lonDeg{0.0};
    double elevationM{0.0};
    double speedMs{0.0};
    double dirFromDeg{0.0};
    int64_t timestampSec{0};
    uint8_t qualityTier{0};
    std::string stationId;
};

struct PoolSpatialCache;

// Shared multi-provider ground-station pool:
// - Fetches StartupBackbone providers on startup via bounded worker pool (<= 6 threads)
// - Lazily activates RegionalLazy / DenseZoomGated providers on padded viewport queries
// - Deduplicates stations within `< dedupRadiusKm` on S^2 with QualityTier priority
// - Routes historical station queries per-variable to each variable's owning provider
class StationProviderPool {
  public:
    explicit StationProviderPool(double dedupRadiusKm = 2.0);
    ~StationProviderPool();

    void addProvider(std::shared_ptr<IStationProvider> provider);

    // Fetches/refreshes StartupBackbone providers (reusing in-RAM snapshot if < 15 min old
    // unless `forceRefresh` is true). Thread-safe.
    bool fetchAllLatest(const std::string &cacheDir, bool forceRefresh = false,
                        std::function<void()> onProgress = nullptr,
                        const std::atomic<bool> *cancelFlag = nullptr);

    // Fetches only unfetched/stale StartupBackbone providers whose bounds
    // intersect `vp` (reusing in-RAM snapshot if < 15 min old). Thread-safe.
    bool fetchRegionLatest(const GeoBounds &vp, const std::string &cacheDir,
                           const std::atomic<bool> *cancelFlag = nullptr);

    // Extracts all stations that have a valid observation for `var`.
    void extractVariable(WeatherVar var,
                         std::vector<DataPoint> &outPoints) const;

    // Extracts stations with a valid `var` observation whose owning provider
    // supports historical queries via fetchHistory() for `var`.
    void extractHistoryCapableVariable(WeatherVar var,
                                       std::vector<DataPoint> &outPoints) const;

    // Extracts co-located observed dew-point temperature Td (deg C) for
    // Humidity Kriging so detrending never uses climatological T.
    void extractHumidityTd(std::vector<DataPoint> &outPoints) const;

    // Extracts all stations that have both windSpeedMs and windDirDeg.
    void extractWindVectors(std::vector<PoolWindObs> &out) const;

    // Fetches viewport-specific observations from lazy/viewport providers whose
    // padded bounds intersect `vp`, deduplicating against existing pool stations
    // with QualityTier priority and registering per-variable ownership.
    bool fetchViewportFor(const GeoBounds &vp, const std::string &cacheDir,
                          WeatherVar var, std::vector<DataPoint> &outPoints,
                          double krigingRangeKm = 350.0,
                          bool historyCapableOnly = false);

    // Routes historical queries to each station's owning provider.
    bool fetchHistory(const std::vector<std::string> &stationIds,
                      WeatherVar var, int64_t startUtc, int64_t endUtc,
                      const std::string &cacheDir,
                      std::vector<DataPoint> &outHistory,
                      std::function<void(float)> progressCb = nullptr,
                      const std::atomic<bool> *cancelFlag = nullptr);

    // Human-readable source breakdown for a given variable.
    std::string sourceSummary(WeatherVar var) const;

    size_t totalStations() const;
    size_t providerCount() const;
    uint64_t versionFor(WeatherVar var) const {
        const size_t idx = static_cast<size_t>(var);
        return (idx < kWeatherVarCount)
                   ? varVersions_[idx].load(std::memory_order_acquire)
                   : 0;
    }
    uint64_t version() const {
        uint64_t total = 0;
        for (size_t i = 0; i < kWeatherVarCount; ++i) {
            total += varVersions_[i].load(std::memory_order_acquire);
        }
        return total;
    }

    bool saveSnapshot(const std::string &path) const;
    bool loadSnapshot(const std::string &path, int maxAgeSec = 1800);

  private:
    struct MergedEntry {
        StationObs obs;
        size_t primaryOwner{0};
        size_t tempOwner{SIZE_MAX};
        size_t solarOwner{SIZE_MAX};
        size_t windOwner{SIZE_MAX};
        size_t pressureOwner{SIZE_MAX};
        size_t humidityOwner{SIZE_MAX};
        size_t precipOwner{SIZE_MAX};
        std::string tempStationId;
        std::string solarStationId;
        std::string windStationId;
        std::string pressureStationId;
        std::string humidityStationId;
        std::string precipStationId;
        QualityTier tempQuality{QualityTier::CitizenIoT};
        QualityTier solarQuality{QualityTier::CitizenIoT};
        QualityTier windQuality{QualityTier::CitizenIoT};
        QualityTier pressureQuality{QualityTier::CitizenIoT};
        QualityTier humidityQuality{QualityTier::CitizenIoT};
        QualityTier precipQuality{QualityTier::CitizenIoT};
        double tempNoiseVar{0.25};
        double solarNoiseVar{625.0};
        double windNoiseVar{0.25};
        double pressureNoiseVar{0.25};
        double humidityNoiseVar{9.0};
        double precipNoiseVar{0.15};
        int64_t tempTimestampSec{0};
        int64_t solarTimestampSec{0};
        int64_t windTimestampSec{0};
        int64_t pressureTimestampSec{0};
        int64_t humidityTimestampSec{0};
        int64_t precipTimestampSec{0};
    };

    static std::optional<double> getVarValue(const StationObs &obs,
                                             WeatherVar var);

    size_t mergeBatch(size_t providerIdx, const IStationProvider &provider,
                      std::vector<StationObs> &batch);

    double dedupRadiusKm_{2.0};
    std::vector<std::shared_ptr<IStationProvider>> providers_;
    std::vector<std::chrono::steady_clock::time_point> providerLastFetch_;
    std::vector<bool> providerFetched_;

    mutable std::mutex mutex_;
    std::vector<MergedEntry> merged_;
    std::unordered_map<std::string, size_t> stationOwner_;
    std::chrono::steady_clock::time_point lastFetchTime_{};
    bool hasFetched_{false};
    uint8_t extractedVarMask_{0};
    std::atomic<uint64_t> varVersions_[kWeatherVarCount]{{0}, {0}, {0},
                                                         {0}, {0}, {0}};
    std::unique_ptr<PoolSpatialCache> spatialCache_;
};

class MultiVarDataset : public IDataset {
  public:
    MultiVarDataset(std::shared_ptr<StationProviderPool> pool, WeatherVar var);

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

    WeatherVar variable() const { return var_; }
    std::string sourceSummary() const;

    static DatasetDisplayConfig configForVariable(WeatherVar var);

  private:
    std::shared_ptr<StationProviderPool> pool_;
    WeatherVar var_{WeatherVar::Temperature};
    DatasetDisplayConfig cfg_;
    std::vector<DataPoint> points_;
};
