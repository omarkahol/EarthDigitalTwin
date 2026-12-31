#include "station_provider.hpp"
#include "chelsa_baseline.hpp"
#include "humidity_baseline.hpp"
#include "pressure_baseline.hpp"
#include "solar_baseline.hpp"

#include "kriging.hpp"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

namespace fs = std::filesystem;

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kEarthRadiusKm = 6371.0;
constexpr int kRamPoolTtlSeconds = 15 * 60; // 15 minutes
constexpr size_t kMaxHttpWorkers = 6;

struct Vec3d {
    double x{0.0};
    double y{0.0};
    double z{0.0};
};

Vec3d latLonToSphere(double latDeg, double lonDeg) {
    const double lat = latDeg * (kPi / 180.0);
    const double lon = lonDeg * (kPi / 180.0);
    const double cosLat = std::cos(lat);
    return {cosLat * std::cos(lon), std::sin(lat), cosLat * std::sin(lon)};
}

double chordDistKm(const Vec3d &a, const Vec3d &b) {
    const double dx = a.x - b.x;
    const double dy = a.y - b.y;
    const double dz = a.z - b.z;
    return std::sqrt(dx * dx + dy * dy + dz * dz) * kEarthRadiusKm;
}

struct CellKey {
    int32_t cx{0};
    int32_t cy{0};
    int32_t cz{0};
    bool operator==(const CellKey &o) const {
        return cx == o.cx && cy == o.cy && cz == o.cz;
    }
};

struct CellKeyHash {
    size_t operator()(const CellKey &k) const noexcept {
        uint64_t h = static_cast<uint64_t>(static_cast<uint32_t>(k.cx)) *
                     73856093ULL;
        h ^= static_cast<uint64_t>(static_cast<uint32_t>(k.cy)) * 19349663ULL;
        h ^= static_cast<uint64_t>(static_cast<uint32_t>(k.cz)) * 83492791ULL;
        return static_cast<size_t>(h);
    }
};

} // namespace

// Persistent per-pool spatial hash + CrowdQC KD-tree cache so small viewport
// merges are O(|batch|) instead of rebuilding the 15,000-station hash every time.
struct PoolSpatialCache {
    double radiusKm{-1.0};
    size_t indexedCount{0};
    std::string firstStationId;
    std::string lastStationId;
    std::vector<Vec3d> keptPos;
    std::unordered_map<CellKey, std::vector<size_t>, CellKeyHash> spatialGrid;

    // Cached CrowdQC official temperature KD-tree
    SphereKDTree officialTempTree;
    std::vector<size_t> officialTempIdx;
    uint64_t officialTempVersion{0};
    uint64_t officialTempBuiltVersion{UINT64_MAX};

    void clear() {
        indexedCount = 0;
        firstStationId.clear();
        lastStationId.clear();
        keptPos.clear();
        spatialGrid.clear();
        officialTempTree = SphereKDTree{};
        officialTempIdx.clear();
        ++officialTempVersion;
        officialTempBuiltVersion = UINT64_MAX;
    }
};

namespace {

template <typename Fn>
void runBounded(size_t count, size_t maxThreads, Fn &&fn) {
    if (count == 0) return;
    const size_t nThreads = std::min(count, std::max<size_t>(1, maxThreads));
    if (nThreads == 1) {
        for (size_t i = 0; i < count; ++i) fn(i);
        return;
    }
    std::atomic<size_t> nextIdx{0};
    std::vector<std::thread> workers;
    workers.reserve(nThreads);
    for (size_t t = 0; t < nThreads; ++t) {
        workers.emplace_back([&]() {
            while (true) {
                const size_t idx =
                    nextIdx.fetch_add(1, std::memory_order_relaxed);
                if (idx >= count) break;
                fn(idx);
            }
        });
    }
    for (auto &w : workers) {
        if (w.joinable()) w.join();
    }
}

double resolveNoiseVar(const StationObs &obs, const IStationProvider &prov,
                       WeatherVar var) {
    if (obs.noiseVar > 0.0) return obs.noiseVar;
    const double s = prov.defaultNoiseStd(var);
    return s * s;
}

} // namespace

StationProviderPool::StationProviderPool(double dedupRadiusKm)
    : dedupRadiusKm_(dedupRadiusKm),
      spatialCache_(std::make_unique<PoolSpatialCache>()) {}

StationProviderPool::~StationProviderPool() = default;

void StationProviderPool::addProvider(
    std::shared_ptr<IStationProvider> provider) {
    if (!provider) return;
    std::lock_guard<std::mutex> lock(mutex_);
    providers_.push_back(std::move(provider));
    providerLastFetch_.push_back({});
    providerFetched_.push_back(false);
}

std::optional<double> StationProviderPool::getVarValue(const StationObs &obs,
                                                       WeatherVar var) {
    switch (var) {
    case WeatherVar::Temperature:
        return obs.tempC;
    case WeatherVar::SolarGhi:
        return obs.solarWm2;
    case WeatherVar::WindSpeed:
        return obs.windSpeedMs;
    case WeatherVar::Pressure: {
        if (!obs.pressureHpa.has_value() || !std::isfinite(*obs.pressureHpa)) {
            return std::nullopt;
        }
        const auto pRef = static_cast<PressureRef>(
            obs.pressureRef <= 3 ? obs.pressureRef : 0);
        // Never silently reduce a known Station-pressure sensor at z=0 when
        // its true elevation is unknown.
        if (pRef == PressureRef::Station && !obs.hasKnownElevation()) {
            return std::nullopt;
        }
        // If both reference frame and elevation are unknown, reject low land
        // pressures (< 960 hPa) that are likely unreduced mountain readings.
        if (pRef == PressureRef::Unknown && !obs.hasKnownElevation() &&
            *obs.pressureHpa < 960.0) {
            return std::nullopt;
        }
        const double tempC = obs.tempC.value_or(
            ChelsaBaseline::fallbackTempC(obs.latDeg, obs.elevationM));
        const double rhPct = obs.humidityPct.value_or(50.0);
        double mslp = 0.0;
        if (!PressureBaseline::normalizeToMslp(
                *obs.pressureHpa, pRef, obs.elevationM, tempC, obs.latDeg, mslp,
                rhPct, true)) {
            return std::nullopt;
        }
        return mslp;
    }
    case WeatherVar::Humidity: {
        if (obs.humidityPct.has_value() && std::isfinite(*obs.humidityPct) &&
            *obs.humidityPct >= 0.5 && *obs.humidityPct <= 100.5) {
            return std::clamp(*obs.humidityPct, 0.0, 100.0);
        }
        if (obs.tempC.has_value() && obs.dewPointC.has_value() &&
            std::isfinite(*obs.tempC) && std::isfinite(*obs.dewPointC) &&
            *obs.dewPointC <= *obs.tempC + 0.5) {
            return HumidityBaseline::rhFromTempDewPoint(
                *obs.tempC, std::min(*obs.dewPointC, *obs.tempC));
        }
        return std::nullopt;
    }
    case WeatherVar::Precip: {
        if (obs.precipMmH.has_value() && std::isfinite(*obs.precipMmH) &&
            *obs.precipMmH >= 0.0 && *obs.precipMmH <= 500.0) {
            return obs.precipMmH;
        }
        return std::nullopt;
    }
    }
    return std::nullopt;
}

bool StationProviderPool::fetchAllLatest(
    const std::string &cacheDir, bool forceRefresh,
    std::function<void()> onProgress, const std::atomic<bool> *cancelFlag) {
    if (cancelFlag && cancelFlag->load(std::memory_order_acquire)) {
        return false;
    }

    std::vector<std::pair<size_t, std::shared_ptr<IStationProvider>>> backbone;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        if (!forceRefresh && hasFetched_) {
            const auto ageSec =
                std::chrono::duration_cast<std::chrono::seconds>(
                    std::chrono::steady_clock::now() - lastFetchTime_)
                    .count();
            if (ageSec >= 0 && ageSec < kRamPoolTtlSeconds &&
                !merged_.empty()) {
                return true;
            }
        }
        if (forceRefresh) {
            merged_.clear();
            stationOwner_.clear();
            std::fill(providerFetched_.begin(), providerFetched_.end(), false);
            std::fill(providerLastFetch_.begin(), providerLastFetch_.end(),
                      std::chrono::steady_clock::time_point{});
            extractedVarMask_ = 0;
            spatialCache_->clear();
            for (size_t vi = 0; vi < kWeatherVarCount; ++vi) {
                varVersions_[vi].fetch_add(1, std::memory_order_acq_rel);
            }
        }
        for (size_t i = 0; i < providers_.size(); ++i) {
            if (providers_[i] &&
                providers_[i]->providerTier() == ProviderTier::StartupBackbone) {
                backbone.emplace_back(i, providers_[i]);
            }
        }
    }

    if (backbone.empty()) return false;

    // Fetch and merge StartupBackbone providers batch-by-batch as each finishes
    // so fast endpoints publish immediately without blocking on slow ones.
    runBounded(backbone.size(), kMaxHttpWorkers, [&](size_t k) {
        if (cancelFlag && cancelFlag->load(std::memory_order_acquire)) return;

        std::vector<StationObs> batch;
        backbone[k].second->fetchLatest(cacheDir, batch);

        if (cancelFlag && cancelFlag->load(std::memory_order_acquire)) return;

        bool notify = false;
        const auto now = std::chrono::steady_clock::now();
        {
            std::lock_guard<std::mutex> lock(mutex_);
            if (cancelFlag && cancelFlag->load(std::memory_order_acquire)) {
                return;
            }
            const size_t pi = backbone[k].first;
            const size_t changed =
                mergeBatch(pi, *backbone[k].second, batch);
            if (pi < providerLastFetch_.size()) {
                providerLastFetch_[pi] = now;
                providerFetched_[pi] = true;
            }
            lastFetchTime_ = now;
            hasFetched_ = !merged_.empty();
            notify = (changed > 0 || hasFetched_);
        }
        if (notify && onProgress) {
            onProgress();
        }
    });

    bool ok = false;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        ok = hasFetched_;
    }
    if (ok && !cacheDir.empty()) {
        saveSnapshot(cacheDir + "/station_pool.bin");
    }
    return ok;
}

bool StationProviderPool::fetchRegionLatest(
    const GeoBounds &vp, const std::string &cacheDir,
    const std::atomic<bool> *cancelFlag) {
    if (cancelFlag && cancelFlag->load(std::memory_order_acquire)) {
        return false;
    }

    std::vector<std::pair<size_t, std::shared_ptr<IStationProvider>>> targets;
    const auto now = std::chrono::steady_clock::now();
    {
        std::lock_guard<std::mutex> lock(mutex_);
        if (hasFetched_ && !merged_.empty()) {
            const auto ageSec =
                std::chrono::duration_cast<std::chrono::seconds>(
                    now - lastFetchTime_)
                    .count();
            if (ageSec >= 0 && ageSec < kRamPoolTtlSeconds) {
                return true;
            }
        }
        for (size_t i = 0; i < providers_.size(); ++i) {
            const auto &p = providers_[i];
            if (!p || p->providerTier() != ProviderTier::StartupBackbone) {
                continue;
            }
            if (!p->bounds().intersects(vp)) {
                continue;
            }
            const bool stale =
                !providerFetched_[i] ||
                std::chrono::duration_cast<std::chrono::seconds>(
                    now - providerLastFetch_[i])
                        .count() >= kRamPoolTtlSeconds;
            if (stale) {
                targets.emplace_back(i, p);
            }
        }
        if (targets.empty()) {
            return !merged_.empty();
        }
    }

    std::atomic<size_t> totalChanged{0};
    runBounded(targets.size(), kMaxHttpWorkers, [&](size_t k) {
        if (cancelFlag && cancelFlag->load(std::memory_order_acquire)) return;

        std::vector<StationObs> batch;
        targets[k].second->fetchLatest(cacheDir, batch);

        if (cancelFlag && cancelFlag->load(std::memory_order_acquire)) return;

        const auto mergeNow = std::chrono::steady_clock::now();
        std::lock_guard<std::mutex> lock(mutex_);
        if (cancelFlag && cancelFlag->load(std::memory_order_acquire)) return;
        const size_t pi = targets[k].first;
        const size_t changed = mergeBatch(pi, *targets[k].second, batch);
        if (changed > 0) {
            totalChanged.fetch_add(changed, std::memory_order_relaxed);
        }
        if (pi < providerLastFetch_.size()) {
            providerLastFetch_[pi] = mergeNow;
            providerFetched_[pi] = true;
        }
        hasFetched_ = !merged_.empty();
    });

    bool ok = false;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        ok = hasFetched_;
    }
    if (ok && totalChanged.load(std::memory_order_relaxed) > 0 &&
        !cacheDir.empty()) {
        saveSnapshot(cacheDir + "/station_pool.bin");
    }
    return ok;
}

size_t StationProviderPool::mergeBatch(size_t providerIdx,
                                       const IStationProvider &provider,
                                       std::vector<StationObs> &batch) {
    size_t changedCount = 0;
    bool tempChanged = false;
    bool solarChanged = false;
    bool windChanged = false;
    bool pressureChanged = false;
    bool humidityChanged = false;
    bool precipChanged = false;
    const double radiusKm = std::max(0.0, dedupRadiusKm_);
    const double cellSize =
        std::max(1e-4, (radiusKm > 0.0 ? radiusKm : 2.0) / kEarthRadiusKm);
    auto cellOf = [cellSize](const Vec3d &p) -> CellKey {
        return {static_cast<int32_t>(std::floor(p.x / cellSize)),
                static_cast<int32_t>(std::floor(p.y / cellSize)),
                static_cast<int32_t>(std::floor(p.z / cellSize))};
    };

    PoolSpatialCache &cache = *spatialCache_;
    const bool cacheValid =
        (cache.radiusKm == radiusKm) &&
        (cache.indexedCount <= merged_.size()) &&
        (cache.indexedCount == 0 ||
         (merged_[0].obs.stationId == cache.firstStationId &&
          merged_[cache.indexedCount - 1].obs.stationId == cache.lastStationId));

    if (!cacheValid) {
        cache.clear();
        cache.radiusKm = radiusKm;
    }

    auto &keptPos = cache.keptPos;
    auto &spatialGrid = cache.spatialGrid;
    if (keptPos.capacity() < merged_.size() + batch.size()) {
        keptPos.reserve(merged_.size() + batch.size());
    }
    if (cache.indexedCount < merged_.size()) {
        if (spatialGrid.bucket_count() < merged_.size() + batch.size()) {
            spatialGrid.reserve(merged_.size() + batch.size());
        }
        for (size_t i = cache.indexedCount; i < merged_.size(); ++i) {
            const Vec3d p =
                latLonToSphere(merged_[i].obs.latDeg, merged_[i].obs.lonDeg);
            keptPos.push_back(p);
            spatialGrid[cellOf(p)].push_back(i);
        }
        cache.indexedCount = merged_.size();
        if (!merged_.empty()) {
            cache.firstStationId = merged_.front().obs.stationId;
            cache.lastStationId = merged_.back().obs.stationId;
        }
    }

    const QualityTier provTier = provider.qualityTier();

    // Partition batch so official/reference observations merge before CitizenIoT
    // in the same batch, allowing CrowdQC to use them.
    std::stable_partition(
        batch.begin(), batch.end(), [provTier](const StationObs &o) {
            const QualityTier qt =
                (o.qualityTier != QualityTier::OfficialNMHS ||
                 provTier == QualityTier::OfficialNMHS)
                    ? o.qualityTier
                    : provTier;
            return qt >= QualityTier::OfficialAviation;
        });

    auto rebuildOfficialTempTree = [&]() {
        std::vector<glm::dvec3> officialPts;
        cache.officialTempIdx.clear();
        officialPts.reserve(merged_.size());
        cache.officialTempIdx.reserve(merged_.size());
        for (size_t i = 0; i < merged_.size(); ++i) {
            if (merged_[i].obs.tempC.has_value() &&
                merged_[i].tempQuality >= QualityTier::OfficialAviation) {
                officialPts.push_back(kriging_math::latLonToUnitSphere(
                    merged_[i].obs.latDeg, merged_[i].obs.lonDeg));
                cache.officialTempIdx.push_back(i);
            }
        }
        cache.officialTempTree = SphereKDTree{};
        if (!officialPts.empty()) {
            cache.officialTempTree.build(officialPts);
        }
        cache.officialTempBuiltVersion = cache.officialTempVersion;
    };

    const SphereKDTree &officialTempTree = cache.officialTempTree;
    const std::vector<size_t> &officialTempIdx = cache.officialTempIdx;

    const int64_t nowUtc = static_cast<int64_t>(std::time(nullptr));
    constexpr int64_t kRealEpochMin = 1577836800LL; // 2020-01-01T00:00:00Z
    const int64_t maxObsAgeSec =
        std::max<int64_t>(3600, provider.maxObsAgeSec());

    for (auto &obs : batch) {
        if (obs.stationId.empty()) continue;
        if (!std::isfinite(obs.latDeg) || !std::isfinite(obs.lonDeg)) continue;
        if (obs.latDeg < -90.0 || obs.latDeg > 90.0 ||
            obs.lonDeg < -180.0 || obs.lonDeg > 180.0) {
            continue;
        }
        if (obs.timestampSec >= kRealEpochMin &&
            (nowUtc - obs.timestampSec > maxObsAgeSec ||
             obs.timestampSec > nowUtc + 3600)) {
            continue;
        }

        const int64_t obsTempTs = (obs.tempTimestampSec > 0)
                                      ? obs.tempTimestampSec
                                      : obs.timestampSec;
        const int64_t obsSolarTs = (obs.solarTimestampSec > 0)
                                       ? obs.solarTimestampSec
                                       : obs.timestampSec;
        const int64_t obsWindTs = (obs.windTimestampSec > 0)
                                      ? obs.windTimestampSec
                                      : obs.timestampSec;

        if (obs.solarWm2.has_value()) {
            bool solarValid = std::isfinite(*obs.solarWm2);
            if (solarValid && obsSolarTs >= kRealEpochMin &&
                (nowUtc - obsSolarTs > 6 * 3600 || obsSolarTs > nowUtc + 3600)) {
                solarValid = false;
            }
            if (solarValid) {
                const SolarAngles sun =
                    computeSolarAngles(obs.latDeg, obs.lonDeg, obsSolarTs);
                const double sunElevDeg = sun.elevRad * (180.0 / kPi);
                const double sinElev = std::max(0.0, std::sin(sun.elevRad));
                const double bsrnMax =
                    1.5 * 1367.0 * std::pow(sinElev, 1.2) + 100.0;
                if ((sunElevDeg < -3.0 && *obs.solarWm2 > 25.0) ||
                    (*obs.solarWm2 > bsrnMax)) {
                    solarValid = false;
                }
            }
            if (!solarValid) {
                obs.solarWm2.reset();
                if (!obs.tempC.has_value() && !obs.windSpeedMs.has_value()) {
                    continue;
                }
            }
        }

        const QualityTier qTier =
            (obs.qualityTier != QualityTier::OfficialNMHS ||
             provTier == QualityTier::OfficialNMHS)
                ? obs.qualityTier
                : provTier;

        if (qTier == QualityTier::CitizenIoT &&
            cache.officialTempBuiltVersion != cache.officialTempVersion) {
            rebuildOfficialTempTree();
        }

        if (qTier == QualityTier::CitizenIoT && obs.tempC.has_value()) {
            bool passQc = false;
            bool hasNearbyOfficial = false;
            const bool obsHasElev = obs.hasKnownElevation();
            if (!officialTempTree.empty()) {
                const auto nbs = officialTempTree.knnQueryLatLon(
                    obs.latDeg, obs.lonDeg, 5);
                std::vector<double> refs;
                refs.reserve(nbs.size());
                for (const auto &nb : nbs) {
                    if (nb.distanceKm > 250.0) continue;
                    const auto &off = merged_[officialTempIdx[nb.index]].obs;
                    const double lapseAdj =
                        (obsHasElev && off.hasKnownElevation())
                            ? 6.5 * (off.elevationM - obs.elevationM) / 1000.0
                            : 0.0;
                    const double tAdj = *off.tempC + lapseAdj;
                    refs.push_back(tAdj);
                }
                if (!refs.empty()) {
                    hasNearbyOfficial = true;
                    std::sort(refs.begin(), refs.end());
                    const double tRef = refs[refs.size() / 2];
                    const double diff = *obs.tempC - tRef;
                    if (diff >= -5.0 && diff <= 3.5) {
                        passQc = true;
                    }
                }
            }
            if (!hasNearbyOfficial &&
                *obs.tempC >= -50.0 && *obs.tempC <= 55.0) {
                passQc = true;
                obs.noiseVar = std::max(obs.noiseVar, 9.0);
            }
            if (!passQc) {
                obs.tempC.reset();
                if (!obs.solarWm2.has_value() && !obs.windSpeedMs.has_value()) {
                    continue;
                }
            }
        }

        if (qTier == QualityTier::CitizenIoT && obs.solarWm2.has_value()) {
            const double clearGhi =
                evaluateClearSky(obs.latDeg, obs.lonDeg, obs.elevationM,
                                 obsSolarTs)
                    .ghi;
            bool solarOk = true;
            if ((clearGhi <= 1.0 && *obs.solarWm2 > 25.0) ||
                (*obs.solarWm2 > std::max(1400.0, 1.45 * clearGhi + 50.0))) {
                solarOk = false;
            }
            // Spatial neighbor QC against official NMHS / reference pyranometers
            if (solarOk && !officialTempTree.empty()) {
                const auto nbs = officialTempTree.knnQueryLatLon(
                    obs.latDeg, obs.lonDeg, 8);
                std::vector<double> refGhi;
                for (const auto &nb : nbs) {
                    if (nb.distanceKm > 100.0) continue;
                    const auto &off = merged_[officialTempIdx[nb.index]].obs;
                    if (off.solarWm2.has_value() &&
                        off.qualityTier >= QualityTier::OfficialNMHS) {
                        refGhi.push_back(*off.solarWm2);
                    }
                }
                if (!refGhi.empty()) {
                    std::sort(refGhi.begin(), refGhi.end());
                    const double refMed = refGhi[refGhi.size() / 2];
                    if (refMed > 150.0) {
                        const double ratio = *obs.solarWm2 / refMed;
                        if (ratio < 0.45 || ratio > 1.65) {
                            solarOk = false;
                        }
                    }
                }
            }
            if (!solarOk) {
                obs.solarWm2.reset();
                if (!obs.tempC.has_value() && !obs.windSpeedMs.has_value()) {
                    continue;
                }
            }
        }

        const Vec3d pos = latLonToSphere(obs.latDeg, obs.lonDeg);
        const CellKey ck = cellOf(pos);

        const bool obsHasElevForDedup = obs.hasKnownElevation();
        size_t dupIdx = merged_.size();
        if (radiusKm > 0.0) {
            for (int dx = -1; dx <= 1 && dupIdx == merged_.size(); ++dx) {
                for (int dy = -1; dy <= 1 && dupIdx == merged_.size(); ++dy) {
                    for (int dz = -1; dz <= 1; ++dz) {
                        const CellKey nk{ck.cx + dx, ck.cy + dy, ck.cz + dz};
                        const auto it = spatialGrid.find(nk);
                        if (it == spatialGrid.end()) continue;
                        for (size_t idx : it->second) {
                            const bool elevCompatible =
                                (!obsHasElevForDedup ||
                                 !merged_[idx].obs.hasKnownElevation()) ||
                                std::abs(merged_[idx].obs.elevationM -
                                         obs.elevationM) < 150.0;
                            if (chordDistKm(pos, keptPos[idx]) < radiusKm &&
                                elevCompatible) {
                                dupIdx = idx;
                                break;
                            }
                        }
                        if (dupIdx != merged_.size()) break;
                    }
                }
            }
        }

        if (dupIdx < merged_.size()) {
            auto &dst = merged_[dupIdx];
            if (!dst.obs.hasKnownElevation() && obsHasElevForDedup) {
                dst.obs.elevationM = obs.elevationM;
                dst.obs.hasElevation = true;
            }
            const bool fresher =
                (obs.timestampSec > dst.obs.timestampSec + 600);
            const int64_t dstTempTs = (dst.tempTimestampSec > 0)
                                          ? dst.tempTimestampSec
                                          : dst.obs.timestampSec;
            const int64_t dstSolarTs = (dst.solarTimestampSec > 0)
                                           ? dst.solarTimestampSec
                                           : dst.obs.timestampSec;
            const int64_t dstWindTs = (dst.windTimestampSec > 0)
                                          ? dst.windTimestampSec
                                          : dst.obs.timestampSec;
            const int64_t dstPressureTs = (dst.pressureTimestampSec > 0)
                                              ? dst.pressureTimestampSec
                                              : dst.obs.timestampSec;
            const int64_t dstHumidityTs = (dst.humidityTimestampSec > 0)
                                              ? dst.humidityTimestampSec
                                              : dst.obs.timestampSec;
            const int64_t dstPrecipTs = (dst.precipTimestampSec > 0)
                                            ? dst.precipTimestampSec
                                            : dst.obs.timestampSec;

            auto shouldOverwrite = [&](bool hasExisting, QualityTier existingQ,
                                       int64_t obsTs, int64_t dstTs) {
                if (!hasExisting) return true;
                // Do not let a significantly stale observation (>6h older)
                // overwrite a fresh official station (e.g. lagging GHCNh vs METAR).
                if (existingQ >= QualityTier::OfficialAviation &&
                    obsTs >= kRealEpochMin && dstTs >= kRealEpochMin &&
                    obsTs + 6 * 3600 < dstTs) {
                    return false;
                }
                // Conversely, a fresh official station (>6h newer) should
                // always replace a significantly stale official one.
                if (qTier >= QualityTier::OfficialAviation &&
                    obsTs >= kRealEpochMin && dstTs >= kRealEpochMin &&
                    dstTs + 6 * 3600 < obsTs) {
                    return true;
                }
                if (qTier > existingQ) return true;
                if (qTier < existingQ) return false;
                return obsTs > dstTs + 600;
            };

            if (obs.tempC.has_value() &&
                shouldOverwrite(dst.obs.tempC.has_value(), dst.tempQuality,
                                obsTempTs, dstTempTs)) {
                dst.obs.tempC = obs.tempC;
                dst.tempOwner = providerIdx;
                dst.tempStationId = obs.stationId;
                dst.tempQuality = qTier;
                dst.tempNoiseVar =
                    resolveNoiseVar(obs, provider, WeatherVar::Temperature);
                dst.tempTimestampSec = obsTempTs;
                tempChanged = true;
                if (qTier >= QualityTier::OfficialAviation) {
                    ++cache.officialTempVersion;
                }
            }
            if (obs.solarWm2.has_value() &&
                shouldOverwrite(dst.obs.solarWm2.has_value(), dst.solarQuality,
                                obsSolarTs, dstSolarTs)) {
                dst.obs.solarWm2 = obs.solarWm2;
                dst.solarOwner = providerIdx;
                dst.solarStationId = obs.stationId;
                dst.solarQuality = qTier;
                dst.solarNoiseVar =
                    resolveNoiseVar(obs, provider, WeatherVar::SolarGhi);
                dst.solarTimestampSec = obsSolarTs;
                solarChanged = true;
            }
            if (obs.windSpeedMs.has_value() &&
                shouldOverwrite(dst.obs.windSpeedMs.has_value(),
                                dst.windQuality, obsWindTs, dstWindTs)) {
                dst.obs.windSpeedMs = obs.windSpeedMs;
                dst.obs.windDirDeg = obs.windDirDeg;
                dst.windOwner = providerIdx;
                dst.windStationId = obs.stationId;
                dst.windQuality = qTier;
                dst.windNoiseVar =
                    resolveNoiseVar(obs, provider, WeatherVar::WindSpeed);
                dst.windTimestampSec = obsWindTs;
                windChanged = true;
            } else if (obs.windDirDeg.has_value() && !dst.obs.windDirDeg.has_value()) {
                dst.obs.windDirDeg = obs.windDirDeg;
            }
            if (!obs.dewPointC.has_value() && obs.tempC.has_value() &&
                obs.humidityPct.has_value() && *obs.humidityPct >= 0.5 &&
                *obs.humidityPct <= 100.5) {
                obs.dewPointC = HumidityBaseline::dewPointFromTempRh(
                    *obs.tempC, std::min(*obs.humidityPct, 100.0));
            }
            if ((obs.humidityPct.has_value() || obs.dewPointC.has_value()) &&
                shouldOverwrite(dst.obs.humidityPct.has_value() ||
                                    dst.obs.dewPointC.has_value(),
                                dst.humidityQuality, obs.timestampSec,
                                dstHumidityTs)) {
                dst.obs.humidityPct = obs.humidityPct;
                dst.obs.dewPointC = obs.dewPointC;
                if (!dst.obs.humidityPct.has_value() && dst.obs.tempC.has_value() &&
                    dst.obs.dewPointC.has_value() &&
                    *dst.obs.dewPointC <= *dst.obs.tempC + 0.5) {
                    dst.obs.humidityPct = HumidityBaseline::rhFromTempDewPoint(
                        *dst.obs.tempC,
                        std::min(*dst.obs.dewPointC, *dst.obs.tempC));
                }
                dst.humidityOwner = providerIdx;
                dst.humidityStationId = obs.stationId;
                dst.humidityQuality = qTier;
                dst.humidityNoiseVar =
                    resolveNoiseVar(obs, provider, WeatherVar::Humidity);
                dst.humidityTimestampSec = obs.timestampSec;
                humidityChanged = true;
            }
            if (obs.pressureHpa.has_value() &&
                shouldOverwrite(dst.obs.pressureHpa.has_value(),
                                dst.pressureQuality, obs.timestampSec,
                                dstPressureTs)) {
                dst.obs.pressureHpa = obs.pressureHpa;
                dst.obs.pressureRef = obs.pressureRef;
                dst.pressureOwner = providerIdx;
                dst.pressureStationId = obs.stationId;
                dst.pressureQuality = qTier;
                dst.pressureNoiseVar =
                    resolveNoiseVar(obs, provider, WeatherVar::Pressure);
                dst.pressureTimestampSec = obs.timestampSec;
                pressureChanged = true;
            }
            if (obs.precipMmH.has_value() &&
                shouldOverwrite(dst.obs.precipMmH.has_value(),
                                dst.precipQuality, obs.timestampSec,
                                dstPrecipTs)) {
                dst.obs.precipMmH = obs.precipMmH;
                dst.precipOwner = providerIdx;
                dst.precipStationId = obs.stationId;
                dst.precipQuality = qTier;
                dst.precipNoiseVar =
                    resolveNoiseVar(obs, provider, WeatherVar::Precip);
                dst.precipTimestampSec = obs.timestampSec;
                precipChanged = true;
            }
            if (obs.snowCm.has_value() &&
                (!dst.obs.snowCm.has_value() || fresher)) {
                dst.obs.snowCm = obs.snowCm;
            }
            if (fresher && qTier >= dst.obs.qualityTier) {
                dst.obs.timestampSec = obs.timestampSec;
                ++changedCount;
            }
            stationOwner_.emplace(obs.stationId, providerIdx);
        } else {
            ++changedCount;
            const size_t newIdx = merged_.size();
            MergedEntry entry;
            entry.obs = std::move(obs);
            entry.obs.qualityTier = qTier;
            entry.primaryOwner = providerIdx;
            if (entry.obs.tempC.has_value()) {
                entry.tempOwner = providerIdx;
                entry.tempStationId = entry.obs.stationId;
                entry.tempQuality = qTier;
                entry.tempNoiseVar =
                    resolveNoiseVar(entry.obs, provider, WeatherVar::Temperature);
                entry.tempTimestampSec = obsTempTs;
                tempChanged = true;
                if (qTier >= QualityTier::OfficialAviation) {
                    ++cache.officialTempVersion;
                }
            }
            if (entry.obs.solarWm2.has_value()) {
                entry.solarOwner = providerIdx;
                entry.solarStationId = entry.obs.stationId;
                entry.solarQuality = qTier;
                entry.solarNoiseVar =
                    resolveNoiseVar(entry.obs, provider, WeatherVar::SolarGhi);
                entry.solarTimestampSec = obsSolarTs;
                solarChanged = true;
            }
            if (entry.obs.windSpeedMs.has_value()) {
                entry.windOwner = providerIdx;
                entry.windStationId = entry.obs.stationId;
                entry.windQuality = qTier;
                entry.windNoiseVar =
                    resolveNoiseVar(entry.obs, provider, WeatherVar::WindSpeed);
                entry.windTimestampSec = obsWindTs;
                windChanged = true;
            }
            if (!entry.obs.dewPointC.has_value() && entry.obs.tempC.has_value() &&
                entry.obs.humidityPct.has_value() &&
                *entry.obs.humidityPct >= 0.5 &&
                *entry.obs.humidityPct <= 100.5) {
                entry.obs.dewPointC = HumidityBaseline::dewPointFromTempRh(
                    *entry.obs.tempC, std::min(*entry.obs.humidityPct, 100.0));
            }
            if (entry.obs.humidityPct.has_value() ||
                entry.obs.dewPointC.has_value()) {
                entry.humidityOwner = providerIdx;
                entry.humidityStationId = entry.obs.stationId;
                entry.humidityQuality = qTier;
                entry.humidityNoiseVar =
                    resolveNoiseVar(entry.obs, provider, WeatherVar::Humidity);
                entry.humidityTimestampSec = entry.obs.timestampSec;
                humidityChanged = true;
            }
            if (entry.obs.pressureHpa.has_value()) {
                entry.pressureOwner = providerIdx;
                entry.pressureStationId = entry.obs.stationId;
                entry.pressureQuality = qTier;
                entry.pressureNoiseVar =
                    resolveNoiseVar(entry.obs, provider, WeatherVar::Pressure);
                entry.pressureTimestampSec = entry.obs.timestampSec;
                pressureChanged = true;
            }
            if (entry.obs.precipMmH.has_value()) {
                entry.precipOwner = providerIdx;
                entry.precipStationId = entry.obs.stationId;
                entry.precipQuality = qTier;
                entry.precipNoiseVar =
                    resolveNoiseVar(entry.obs, provider, WeatherVar::Precip);
                entry.precipTimestampSec = entry.obs.timestampSec;
                precipChanged = true;
            }

            stationOwner_[entry.obs.stationId] = providerIdx;
            merged_.push_back(std::move(entry));
            keptPos.push_back(pos);
            spatialGrid[ck].push_back(newIdx);
        }
    }
    cache.indexedCount = merged_.size();
    if (!merged_.empty()) {
        cache.firstStationId = merged_.front().obs.stationId;
        cache.lastStationId = merged_.back().obs.stationId;
    }
    if (tempChanged) {
        varVersions_[static_cast<size_t>(WeatherVar::Temperature)].fetch_add(
            1, std::memory_order_acq_rel);
    }
    if (solarChanged) {
        varVersions_[static_cast<size_t>(WeatherVar::SolarGhi)].fetch_add(
            1, std::memory_order_acq_rel);
    }
    if (windChanged) {
        varVersions_[static_cast<size_t>(WeatherVar::WindSpeed)].fetch_add(
            1, std::memory_order_acq_rel);
    }
    if (pressureChanged) {
        varVersions_[static_cast<size_t>(WeatherVar::Pressure)].fetch_add(
            1, std::memory_order_acq_rel);
    }
    if (humidityChanged) {
        varVersions_[static_cast<size_t>(WeatherVar::Humidity)].fetch_add(
            1, std::memory_order_acq_rel);
    }
    if (precipChanged) {
        varVersions_[static_cast<size_t>(WeatherVar::Precip)].fetch_add(
            1, std::memory_order_acq_rel);
    }
    return changedCount;
}

void StationProviderPool::extractVariable(
    WeatherVar var, std::vector<DataPoint> &outPoints) const {
    std::lock_guard<std::mutex> lock(mutex_);
    outPoints.clear();
    outPoints.reserve(merged_.size());

    for (const auto &entry : merged_) {
        const auto val = getVarValue(entry.obs, var);
        if (!val.has_value() || !std::isfinite(*val)) continue;

        DataPoint dp;
        int64_t varTs = entry.obs.timestampSec;
        switch (var) {
        case WeatherVar::Temperature:
            dp.stationId = entry.tempStationId.empty() ? entry.obs.stationId
                                                       : entry.tempStationId;
            dp.qualityTier = static_cast<uint8_t>(entry.tempQuality);
            dp.noiseVar = entry.tempNoiseVar;
            if (entry.tempTimestampSec > 0) varTs = entry.tempTimestampSec;
            break;
        case WeatherVar::SolarGhi:
            dp.stationId = entry.solarStationId.empty() ? entry.obs.stationId
                                                        : entry.solarStationId;
            dp.qualityTier = static_cast<uint8_t>(entry.solarQuality);
            dp.noiseVar = entry.solarNoiseVar;
            if (entry.solarTimestampSec > 0) varTs = entry.solarTimestampSec;
            break;
        case WeatherVar::WindSpeed:
            dp.stationId = entry.windStationId.empty() ? entry.obs.stationId
                                                       : entry.windStationId;
            dp.qualityTier = static_cast<uint8_t>(entry.windQuality);
            dp.noiseVar = entry.windNoiseVar;
            if (entry.windTimestampSec > 0) varTs = entry.windTimestampSec;
            break;
        case WeatherVar::Pressure:
            dp.stationId = entry.pressureStationId.empty()
                               ? entry.obs.stationId
                               : entry.pressureStationId;
            dp.qualityTier = static_cast<uint8_t>(entry.pressureQuality);
            dp.noiseVar = entry.pressureNoiseVar;
            if (entry.pressureTimestampSec > 0) {
                varTs = entry.pressureTimestampSec;
            }
            break;
        case WeatherVar::Humidity:
            dp.stationId = entry.humidityStationId.empty()
                               ? entry.obs.stationId
                               : entry.humidityStationId;
            dp.qualityTier = static_cast<uint8_t>(entry.humidityQuality);
            dp.noiseVar = entry.humidityNoiseVar;
            if (entry.humidityTimestampSec > 0) {
                varTs = entry.humidityTimestampSec;
            }
            break;
        case WeatherVar::Precip:
            dp.stationId = entry.precipStationId.empty() ? entry.obs.stationId
                                                         : entry.precipStationId;
            dp.qualityTier = static_cast<uint8_t>(entry.precipQuality);
            dp.noiseVar = entry.precipNoiseVar;
            if (entry.precipTimestampSec > 0) {
                varTs = entry.precipTimestampSec;
            }
            break;
        }
        dp.latDeg = entry.obs.latDeg;
        dp.lonDeg = entry.obs.lonDeg;
        dp.elevationM = entry.obs.elevationM;
        dp.value = *val;
        dp.timestampSec = varTs;
        outPoints.push_back(std::move(dp));
    }
}

void StationProviderPool::extractHistoryCapableVariable(
    WeatherVar var, std::vector<DataPoint> &outPoints) const {
    std::lock_guard<std::mutex> lock(mutex_);
    outPoints.clear();
    outPoints.reserve(merged_.size());

    for (const auto &entry : merged_) {
        const auto val = getVarValue(entry.obs, var);
        if (!val.has_value() || !std::isfinite(*val)) continue;

        size_t owner = entry.primaryOwner;
        std::string sid = entry.obs.stationId;
        QualityTier qt = entry.obs.qualityTier;
        double nvar = entry.obs.noiseVar;
        int64_t varTs = entry.obs.timestampSec;
        switch (var) {
        case WeatherVar::Temperature:
            if (entry.tempOwner < providers_.size()) owner = entry.tempOwner;
            if (!entry.tempStationId.empty()) sid = entry.tempStationId;
            qt = entry.tempQuality;
            nvar = entry.tempNoiseVar;
            if (entry.tempTimestampSec > 0) varTs = entry.tempTimestampSec;
            break;
        case WeatherVar::SolarGhi:
            if (entry.solarOwner < providers_.size()) owner = entry.solarOwner;
            if (!entry.solarStationId.empty()) sid = entry.solarStationId;
            qt = entry.solarQuality;
            nvar = entry.solarNoiseVar;
            if (entry.solarTimestampSec > 0) varTs = entry.solarTimestampSec;
            break;
        case WeatherVar::WindSpeed:
            if (entry.windOwner < providers_.size()) owner = entry.windOwner;
            if (!entry.windStationId.empty()) sid = entry.windStationId;
            qt = entry.windQuality;
            nvar = entry.windNoiseVar;
            if (entry.windTimestampSec > 0) varTs = entry.windTimestampSec;
            break;
        case WeatherVar::Pressure:
            if (entry.pressureOwner < providers_.size()) {
                owner = entry.pressureOwner;
            }
            if (!entry.pressureStationId.empty()) sid = entry.pressureStationId;
            qt = entry.pressureQuality;
            nvar = entry.pressureNoiseVar;
            if (entry.pressureTimestampSec > 0) {
                varTs = entry.pressureTimestampSec;
            }
            break;
        case WeatherVar::Humidity:
            if (entry.humidityOwner < providers_.size()) {
                owner = entry.humidityOwner;
            }
            if (!entry.humidityStationId.empty()) sid = entry.humidityStationId;
            qt = entry.humidityQuality;
            nvar = entry.humidityNoiseVar;
            if (entry.humidityTimestampSec > 0) {
                varTs = entry.humidityTimestampSec;
            }
            break;
        case WeatherVar::Precip:
            if (entry.precipOwner < providers_.size()) {
                owner = entry.precipOwner;
            }
            if (!entry.precipStationId.empty()) sid = entry.precipStationId;
            qt = entry.precipQuality;
            nvar = entry.precipNoiseVar;
            if (entry.precipTimestampSec > 0) varTs = entry.precipTimestampSec;
            break;
        }
        if (owner >= providers_.size() || !providers_[owner] ||
            !providers_[owner]->supportsHistory(var)) {
            continue;
        }
        DataPoint dp;
        dp.stationId = std::move(sid);
        dp.qualityTier = static_cast<uint8_t>(qt);
        dp.noiseVar = nvar;
        dp.latDeg = entry.obs.latDeg;
        dp.lonDeg = entry.obs.lonDeg;
        dp.elevationM = entry.obs.elevationM;
        dp.value = *val;
        dp.timestampSec = varTs;
        outPoints.push_back(std::move(dp));
    }
}

void StationProviderPool::extractHumidityTd(
    std::vector<DataPoint> &outPoints) const {
    std::lock_guard<std::mutex> lock(mutex_);
    outPoints.clear();
    outPoints.reserve(merged_.size());

    for (const auto &entry : merged_) {
        double tdC = 0.0;
        bool ok = false;
        if (entry.obs.tempC.has_value()) {
            ok = HumidityBaseline::sanitizeAndConvertToTd(
                *entry.obs.tempC, entry.obs.humidityPct, entry.obs.dewPointC,
                tdC);
        } else if (entry.obs.dewPointC.has_value() &&
                   std::isfinite(*entry.obs.dewPointC) &&
                   *entry.obs.dewPointC >= -90.0 &&
                   *entry.obs.dewPointC <= 40.0) {
            tdC = *entry.obs.dewPointC;
            ok = true;
        }
        if (!ok || !std::isfinite(tdC)) continue;

        DataPoint dp;
        dp.stationId = entry.humidityStationId.empty()
                           ? entry.obs.stationId
                           : entry.humidityStationId;
        dp.qualityTier = static_cast<uint8_t>(entry.humidityQuality);
        const double tdStd = HumidityBaseline::defaultTdNoiseStd(
            entry.humidityQuality);
        dp.noiseVar = tdStd * tdStd;
        dp.latDeg = entry.obs.latDeg;
        dp.lonDeg = entry.obs.lonDeg;
        dp.elevationM = entry.obs.elevationM;
        dp.value = tdC;
        dp.timestampSec = (entry.humidityTimestampSec > 0)
                              ? entry.humidityTimestampSec
                              : entry.obs.timestampSec;
        outPoints.push_back(std::move(dp));
    }
}

void StationProviderPool::extractWindVectors(
    std::vector<PoolWindObs> &out) const {
    std::lock_guard<std::mutex> lock(mutex_);
    out.clear();
    out.reserve(merged_.size());
    for (const auto &entry : merged_) {
        if (!entry.obs.windSpeedMs.has_value() ||
            !entry.obs.windDirDeg.has_value() ||
            !std::isfinite(*entry.obs.windSpeedMs) ||
            !std::isfinite(*entry.obs.windDirDeg)) {
            continue;
        }
        PoolWindObs w;
        w.latDeg = entry.obs.latDeg;
        w.lonDeg = entry.obs.lonDeg;
        w.elevationM = entry.obs.elevationM;
        w.speedMs = *entry.obs.windSpeedMs;
        w.dirFromDeg = *entry.obs.windDirDeg;
        w.timestampSec = (entry.windTimestampSec > 0) ? entry.windTimestampSec
                                                      : entry.obs.timestampSec;
        w.qualityTier = static_cast<uint8_t>(entry.windQuality);
        w.stationId = entry.windStationId.empty() ? entry.obs.stationId
                                                  : entry.windStationId;
        out.push_back(std::move(w));
    }
}

bool StationProviderPool::fetchViewportFor(const GeoBounds &vp,
                                           const std::string &cacheDir,
                                           WeatherVar var,
                                           std::vector<DataPoint> &outPoints,
                                           double krigingRangeKm,
                                           bool historyCapableOnly) {
    outPoints.clear();

    const GeoBounds paddedVp = vp.paddedByKm(1.5 * std::max(0.0, krigingRangeKm));
    const double vpSpan = vp.maxSpanDeg();
    const auto now = std::chrono::steady_clock::now();

    struct Task {
        size_t idx{0};
        std::shared_ptr<IStationProvider> provider;
        bool useBulkLatest{false};
    };
    std::vector<Task> tasks;

    {
        std::lock_guard<std::mutex> lock(mutex_);
        for (size_t i = 0; i < providers_.size(); ++i) {
            const auto &p = providers_[i];
            if (!p) continue;
            if (!hasVar(p->supportedVars(), var)) continue;
            if (historyCapableOnly && !p->supportsHistory(var)) continue;
            if (!p->bounds().intersects(paddedVp)) continue;
            if (vpSpan > p->maxViewportSpanDeg()) continue;

            if (p->providerTier() != ProviderTier::StartupBackbone &&
                p->fetchMode() == FetchMode::BulkSnapshot) {
                const bool stale =
                    !providerFetched_[i] ||
                    std::chrono::duration_cast<std::chrono::seconds>(
                        now - providerLastFetch_[i])
                            .count() >= kRamPoolTtlSeconds;
                if (stale) {
                    tasks.push_back({i, p, true});
                }
            } else if (p->fetchMode() == FetchMode::StationCatalog ||
                       p->providerTier() != ProviderTier::StartupBackbone) {
                tasks.push_back({i, p, false});
            }
        }
    }

    const uint8_t varBit =
        static_cast<uint8_t>(1u << static_cast<uint8_t>(var));

    if (tasks.empty()) {
        bool needExtract = false;
        {
            std::lock_guard<std::mutex> lock(mutex_);
            needExtract = (extractedVarMask_ & varBit) == 0;
        }
        if (needExtract) {
            extractVariable(var, outPoints);
            if (!outPoints.empty()) {
                std::lock_guard<std::mutex> lock(mutex_);
                extractedVarMask_ |= varBit;
                return true;
            }
        }
        return false;
    }

    std::vector<std::vector<StationObs>> vpResults(tasks.size());
    runBounded(tasks.size(), kMaxHttpWorkers, [&](size_t k) {
        if (tasks[k].useBulkLatest) {
            tasks[k].provider->fetchLatest(cacheDir, vpResults[k]);
        } else {
            tasks[k].provider->fetchViewport(paddedVp, cacheDir,
                                             vpResults[k]);
        }
    });

    size_t totalChanged = 0;
    bool needExtract = false;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        for (size_t k = 0; k < tasks.size(); ++k) {
            const size_t pi = tasks[k].idx;
            if (!vpResults[k].empty()) {
                totalChanged +=
                    mergeBatch(pi, *tasks[k].provider, vpResults[k]);
            }
            if ((tasks[k].useBulkLatest ||
                 tasks[k].provider->fetchMode() == FetchMode::StationCatalog) &&
                pi < providerLastFetch_.size()) {
                providerLastFetch_[pi] = now;
                providerFetched_[pi] = true;
            }
        }
        needExtract = (totalChanged > 0) || ((extractedVarMask_ & varBit) == 0);
    }

    if (!needExtract) {
        return false;
    }

    extractVariable(var, outPoints);
    if (!outPoints.empty()) {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            extractedVarMask_ |= varBit;
        }
        if (totalChanged > 0 && !cacheDir.empty()) {
            saveSnapshot(cacheDir + "/station_pool.bin");
        }
        return true;
    }
    return false;
}

bool StationProviderPool::saveSnapshot(const std::string &path) const {
    std::vector<MergedEntry> copy;
    std::vector<std::string> provNames;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        if (merged_.empty()) return false;
        copy = merged_;
        provNames.reserve(providers_.size());
        for (const auto &p : providers_) {
            provNames.push_back(p ? p->name() : std::string{});
        }
    }

    std::error_code ec;
    const fs::path target(path);
    if (!target.parent_path().empty()) {
        fs::create_directories(target.parent_path(), ec);
    }
    const fs::path tmpPath = path + ".tmp";
    {
        std::ofstream out(tmpPath, std::ios::binary | std::ios::trunc);
        if (!out) return false;
        const char magic[4] = {'S', 'T', 'N', '5'};
        const uint32_t count = static_cast<uint32_t>(copy.size());
        out.write(magic, 4);
        out.write(reinterpret_cast<const char *>(&count), sizeof(count));

        auto writeStr = [&](const std::string &s) {
            const uint16_t len = static_cast<uint16_t>(
                std::min<size_t>(s.size(), 65535));
            out.write(reinterpret_cast<const char *>(&len), sizeof(len));
            if (len > 0) out.write(s.data(), len);
        };
        auto encodeOwner = [&](size_t idx) -> uint16_t {
            return (idx < provNames.size() && idx < 0xFFFEu)
                       ? static_cast<uint16_t>(idx)
                       : uint16_t{0xFFFFu};
        };

        const uint16_t nProvs = static_cast<uint16_t>(
            std::min<size_t>(provNames.size(), 0xFFFEu));
        out.write(reinterpret_cast<const char *>(&nProvs), sizeof(nProvs));
        for (uint16_t pi = 0; pi < nProvs; ++pi) {
            writeStr(provNames[pi]);
        }

        for (const auto &e : copy) {
            writeStr(e.obs.stationId);
            out.write(reinterpret_cast<const char *>(&e.obs.latDeg),
                      sizeof(double));
            out.write(reinterpret_cast<const char *>(&e.obs.lonDeg),
                      sizeof(double));
            out.write(reinterpret_cast<const char *>(&e.obs.elevationM),
                      sizeof(double));
            out.write(reinterpret_cast<const char *>(&e.obs.timestampSec),
                      sizeof(int64_t));
            const uint8_t qBase = static_cast<uint8_t>(e.obs.qualityTier);
            out.write(reinterpret_cast<const char *>(&qBase), 1);

            const uint16_t pOwn = encodeOwner(e.primaryOwner);
            out.write(reinterpret_cast<const char *>(&pOwn), sizeof(pOwn));

            const uint8_t mask =
                (e.obs.tempC.has_value() ? 1u : 0u) |
                (e.obs.solarWm2.has_value() ? 2u : 0u) |
                (e.obs.windSpeedMs.has_value() ? 4u : 0u) |
                (e.obs.hasKnownElevation() ? 8u : 0u) |
                (e.obs.windDirDeg.has_value() ? 16u : 0u) |
                ((e.obs.humidityPct.has_value() || e.obs.dewPointC.has_value())
                     ? 32u
                     : 0u) |
                (e.obs.pressureHpa.has_value() ? 64u : 0u) |
                (e.obs.precipMmH.has_value() ? 128u : 0u);
            out.write(reinterpret_cast<const char *>(&mask), 1);

            if (mask & 1u) {
                const double v = *e.obs.tempC;
                const uint8_t q = static_cast<uint8_t>(e.tempQuality);
                const uint16_t own = encodeOwner(e.tempOwner);
                out.write(reinterpret_cast<const char *>(&v), sizeof(double));
                out.write(reinterpret_cast<const char *>(&e.tempNoiseVar),
                          sizeof(double));
                out.write(reinterpret_cast<const char *>(&q), 1);
                out.write(reinterpret_cast<const char *>(&own), sizeof(own));
                out.write(reinterpret_cast<const char *>(&e.tempTimestampSec),
                          sizeof(int64_t));
                writeStr(e.tempStationId);
            }
            if (mask & 2u) {
                const double v = *e.obs.solarWm2;
                const uint8_t q = static_cast<uint8_t>(e.solarQuality);
                const uint16_t own = encodeOwner(e.solarOwner);
                out.write(reinterpret_cast<const char *>(&v), sizeof(double));
                out.write(reinterpret_cast<const char *>(&e.solarNoiseVar),
                          sizeof(double));
                out.write(reinterpret_cast<const char *>(&q), 1);
                out.write(reinterpret_cast<const char *>(&own), sizeof(own));
                out.write(reinterpret_cast<const char *>(&e.solarTimestampSec),
                          sizeof(int64_t));
                writeStr(e.solarStationId);
            }
            if (mask & 4u) {
                const double v = *e.obs.windSpeedMs;
                const uint8_t q = static_cast<uint8_t>(e.windQuality);
                const uint16_t own = encodeOwner(e.windOwner);
                out.write(reinterpret_cast<const char *>(&v), sizeof(double));
                out.write(reinterpret_cast<const char *>(&e.windNoiseVar),
                          sizeof(double));
                out.write(reinterpret_cast<const char *>(&q), 1);
                out.write(reinterpret_cast<const char *>(&own), sizeof(own));
                out.write(reinterpret_cast<const char *>(&e.windTimestampSec),
                          sizeof(int64_t));
                writeStr(e.windStationId);
            }
            if (mask & 16u) {
                const double v = *e.obs.windDirDeg;
                out.write(reinterpret_cast<const char *>(&v), sizeof(double));
            }
            if (mask & 32u) {
                const double rh =
                    e.obs.humidityPct.value_or(std::numeric_limits<double>::quiet_NaN());
                const double td =
                    e.obs.dewPointC.value_or(std::numeric_limits<double>::quiet_NaN());
                const uint8_t q = static_cast<uint8_t>(e.humidityQuality);
                const uint16_t own = encodeOwner(e.humidityOwner);
                out.write(reinterpret_cast<const char *>(&rh), sizeof(double));
                out.write(reinterpret_cast<const char *>(&td), sizeof(double));
                out.write(reinterpret_cast<const char *>(&e.humidityNoiseVar),
                          sizeof(double));
                out.write(reinterpret_cast<const char *>(&q), 1);
                out.write(reinterpret_cast<const char *>(&own), sizeof(own));
                out.write(reinterpret_cast<const char *>(&e.humidityTimestampSec),
                          sizeof(int64_t));
                writeStr(e.humidityStationId);
            }
            if (mask & 64u) {
                const double v = *e.obs.pressureHpa;
                const uint8_t q = static_cast<uint8_t>(e.pressureQuality);
                const uint16_t own = encodeOwner(e.pressureOwner);
                out.write(reinterpret_cast<const char *>(&v), sizeof(double));
                out.write(reinterpret_cast<const char *>(&e.pressureNoiseVar),
                          sizeof(double));
                out.write(reinterpret_cast<const char *>(&q), 1);
                out.write(reinterpret_cast<const char *>(&own), sizeof(own));
                out.write(reinterpret_cast<const char *>(&e.pressureTimestampSec),
                          sizeof(int64_t));
                out.write(reinterpret_cast<const char *>(&e.obs.pressureRef),
                          1);
                writeStr(e.pressureStationId);
            }
            if (mask & 128u) {
                const double v = *e.obs.precipMmH;
                const uint8_t q = static_cast<uint8_t>(e.precipQuality);
                const uint16_t own = encodeOwner(e.precipOwner);
                out.write(reinterpret_cast<const char *>(&v), sizeof(double));
                out.write(reinterpret_cast<const char *>(&e.precipNoiseVar),
                          sizeof(double));
                out.write(reinterpret_cast<const char *>(&q), 1);
                out.write(reinterpret_cast<const char *>(&own), sizeof(own));
                out.write(reinterpret_cast<const char *>(&e.precipTimestampSec),
                          sizeof(int64_t));
                writeStr(e.precipStationId);
            }
        }
        out.flush();
        if (!out) {
            out.close();
            fs::remove(tmpPath, ec);
            return false;
        }
    }
    fs::rename(tmpPath, target, ec);
    if (ec) {
        fs::remove(tmpPath, ec);
        return false;
    }
    return true;
}

bool StationProviderPool::loadSnapshot(const std::string &path,
                                       int maxAgeSec) {
    std::error_code ec;
    if (!fs::exists(path, ec)) return false;
    int64_t fileAgeSec = -1;
    {
        const auto ftime = fs::last_write_time(path, ec);
        if (!ec) {
            fileAgeSec = std::chrono::duration_cast<std::chrono::seconds>(
                             fs::file_time_type::clock::now() - ftime)
                             .count();
            if (maxAgeSec > 0 && fileAgeSec > maxAgeSec) return false;
        }
    }

    std::ifstream in(path, std::ios::binary);
    if (!in) return false;
    char magic[4]{};
    in.read(magic, 4);
    const bool isV1 = (std::memcmp(magic, "STN1", 4) == 0);
    const bool isV2 = (std::memcmp(magic, "STN2", 4) == 0);
    const bool isV3 = (std::memcmp(magic, "STN3", 4) == 0);
    const bool isV4 = (std::memcmp(magic, "STN4", 4) == 0);
    const bool isV5 = (std::memcmp(magic, "STN5", 4) == 0);
    if (!in || (!isV1 && !isV2 && !isV3 && !isV4 && !isV5)) return false;
    uint32_t count = 0;
    in.read(reinterpret_cast<char *>(&count), sizeof(count));
    if (!in || count == 0 || count > 500000) return false;

    auto readStr = [&](std::string &s) -> bool {
        uint16_t len = 0;
        in.read(reinterpret_cast<char *>(&len), sizeof(len));
        if (!in) return false;
        s.resize(len);
        if (len > 0) in.read(s.data(), len);
        return static_cast<bool>(in);
    };

    std::vector<std::string> snapProvNames;
    if (isV2 || isV3 || isV4 || isV5) {
        uint16_t nProvs = 0;
        in.read(reinterpret_cast<char *>(&nProvs), sizeof(nProvs));
        if (!in) return false;
        snapProvNames.resize(nProvs);
        for (uint16_t pi = 0; pi < nProvs; ++pi) {
            if (!readStr(snapProvNames[pi])) return false;
        }
    }

    std::unordered_map<std::string, size_t> currentProvByName;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        for (size_t i = 0; i < providers_.size(); ++i) {
            if (providers_[i]) currentProvByName[providers_[i]->name()] = i;
        }
    }
    auto resolveOwner = [&](uint16_t snapIdx) -> size_t {
        if (snapIdx >= snapProvNames.size()) return SIZE_MAX;
        const auto it = currentProvByName.find(snapProvNames[snapIdx]);
        return (it != currentProvByName.end()) ? it->second : SIZE_MAX;
    };

    std::vector<MergedEntry> loaded;
    loaded.reserve(count);
    for (uint32_t i = 0; i < count; ++i) {
        MergedEntry e{};
        if (!readStr(e.obs.stationId)) return false;
        in.read(reinterpret_cast<char *>(&e.obs.latDeg), sizeof(double));
        in.read(reinterpret_cast<char *>(&e.obs.lonDeg), sizeof(double));
        in.read(reinterpret_cast<char *>(&e.obs.elevationM), sizeof(double));
        in.read(reinterpret_cast<char *>(&e.obs.timestampSec), sizeof(int64_t));
        uint8_t qBase = 0, mask = 0;
        in.read(reinterpret_cast<char *>(&qBase), 1);
        if (isV2 || isV3 || isV4 || isV5) {
            uint16_t pOwn = 0xFFFFu;
            in.read(reinterpret_cast<char *>(&pOwn), sizeof(pOwn));
            e.primaryOwner = resolveOwner(pOwn);
        }
        in.read(reinterpret_cast<char *>(&mask), 1);
        if (!in) return false;
        e.obs.qualityTier = static_cast<QualityTier>(qBase);
        e.obs.hasElevation =
            ((mask & 8u) != 0) ||
            (std::isfinite(e.obs.elevationM) && std::abs(e.obs.elevationM) > 1e-3);

        if (mask & 1u) {
            double v = 0.0;
            uint8_t q = 0;
            in.read(reinterpret_cast<char *>(&v), sizeof(double));
            in.read(reinterpret_cast<char *>(&e.tempNoiseVar), sizeof(double));
            in.read(reinterpret_cast<char *>(&q), 1);
            if (isV2 || isV3 || isV4 || isV5) {
                uint16_t own = 0xFFFFu;
                in.read(reinterpret_cast<char *>(&own), sizeof(own));
                e.tempOwner = resolveOwner(own);
            }
            if (isV3 || isV4 || isV5) {
                in.read(reinterpret_cast<char *>(&e.tempTimestampSec),
                        sizeof(int64_t));
            } else {
                e.tempTimestampSec = e.obs.timestampSec;
            }
            if (!readStr(e.tempStationId)) return false;
            e.obs.tempC = v;
            e.tempQuality = static_cast<QualityTier>(q);
        }
        if (mask & 2u) {
            double v = 0.0;
            uint8_t q = 0;
            in.read(reinterpret_cast<char *>(&v), sizeof(double));
            in.read(reinterpret_cast<char *>(&e.solarNoiseVar), sizeof(double));
            in.read(reinterpret_cast<char *>(&q), 1);
            if (isV2 || isV3 || isV4 || isV5) {
                uint16_t own = 0xFFFFu;
                in.read(reinterpret_cast<char *>(&own), sizeof(own));
                e.solarOwner = resolveOwner(own);
            }
            if (isV3 || isV4 || isV5) {
                in.read(reinterpret_cast<char *>(&e.solarTimestampSec),
                        sizeof(int64_t));
            } else {
                e.solarTimestampSec = e.obs.timestampSec;
            }
            if (!readStr(e.solarStationId)) return false;
            e.obs.solarWm2 = v;
            e.solarQuality = static_cast<QualityTier>(q);
        }
        if (mask & 4u) {
            double v = 0.0;
            uint8_t q = 0;
            in.read(reinterpret_cast<char *>(&v), sizeof(double));
            in.read(reinterpret_cast<char *>(&e.windNoiseVar), sizeof(double));
            in.read(reinterpret_cast<char *>(&q), 1);
            if (isV2 || isV3 || isV4 || isV5) {
                uint16_t own = 0xFFFFu;
                in.read(reinterpret_cast<char *>(&own), sizeof(own));
                e.windOwner = resolveOwner(own);
            }
            if (isV3 || isV4 || isV5) {
                in.read(reinterpret_cast<char *>(&e.windTimestampSec),
                        sizeof(int64_t));
            } else {
                e.windTimestampSec = e.obs.timestampSec;
            }
            if (!readStr(e.windStationId)) return false;
            e.obs.windSpeedMs = v;
            e.windQuality = static_cast<QualityTier>(q);
        }
        if ((isV4 || isV5) && (mask & 16u)) {
            double wd = 0.0;
            in.read(reinterpret_cast<char *>(&wd), sizeof(double));
            if (std::isfinite(wd)) e.obs.windDirDeg = wd;
        }
        if ((isV4 || isV5) && (mask & 32u)) {
            double rh = 0.0, td = 0.0;
            uint8_t q = 0;
            uint16_t own = 0xFFFFu;
            in.read(reinterpret_cast<char *>(&rh), sizeof(double));
            in.read(reinterpret_cast<char *>(&td), sizeof(double));
            in.read(reinterpret_cast<char *>(&e.humidityNoiseVar), sizeof(double));
            in.read(reinterpret_cast<char *>(&q), 1);
            in.read(reinterpret_cast<char *>(&own), sizeof(own));
            in.read(reinterpret_cast<char *>(&e.humidityTimestampSec),
                    sizeof(int64_t));
            if (!readStr(e.humidityStationId)) return false;
            if (std::isfinite(rh)) e.obs.humidityPct = rh;
            if (std::isfinite(td)) e.obs.dewPointC = td;
            e.humidityQuality = static_cast<QualityTier>(q);
            e.humidityOwner = resolveOwner(own);
        }
        if ((isV4 || isV5) && (mask & 64u)) {
            double p = 0.0;
            uint8_t q = 0;
            uint16_t own = 0xFFFFu;
            in.read(reinterpret_cast<char *>(&p), sizeof(double));
            in.read(reinterpret_cast<char *>(&e.pressureNoiseVar), sizeof(double));
            in.read(reinterpret_cast<char *>(&q), 1);
            in.read(reinterpret_cast<char *>(&own), sizeof(own));
            in.read(reinterpret_cast<char *>(&e.pressureTimestampSec),
                    sizeof(int64_t));
            if (isV5) {
                in.read(reinterpret_cast<char *>(&e.obs.pressureRef), 1);
            }
            if (!readStr(e.pressureStationId)) return false;
            e.obs.pressureHpa = p;
            e.pressureQuality = static_cast<QualityTier>(q);
            e.pressureOwner = resolveOwner(own);
        }
        if ((isV4 || isV5) && (mask & 128u)) {
            double r = 0.0;
            uint8_t q = 0;
            uint16_t own = 0xFFFFu;
            in.read(reinterpret_cast<char *>(&r), sizeof(double));
            in.read(reinterpret_cast<char *>(&e.precipNoiseVar), sizeof(double));
            in.read(reinterpret_cast<char *>(&q), 1);
            in.read(reinterpret_cast<char *>(&own), sizeof(own));
            in.read(reinterpret_cast<char *>(&e.precipTimestampSec),
                    sizeof(int64_t));
            if (!readStr(e.precipStationId)) return false;
            e.obs.precipMmH = r;
            e.precipQuality = static_cast<QualityTier>(q);
            e.precipOwner = resolveOwner(own);
        }
        loaded.push_back(std::move(e));
    }

    std::lock_guard<std::mutex> lock(mutex_);
    if (!merged_.empty()) return false;
    merged_ = std::move(loaded);
    stationOwner_.clear();
    for (size_t i = 0; i < merged_.size(); ++i) {
        if (merged_[i].primaryOwner < providers_.size()) {
            stationOwner_[merged_[i].obs.stationId] = merged_[i].primaryOwner;
        }
    }
    hasFetched_ = !merged_.empty();
    if (hasFetched_ && fileAgeSec >= 0 && fileAgeSec < kRamPoolTtlSeconds) {
        lastFetchTime_ = std::chrono::steady_clock::now() -
                         std::chrono::seconds(fileAgeSec);
        auto markOwn = [&](size_t own) {
            if (own < providerFetched_.size()) {
                providerFetched_[own] = true;
                providerLastFetch_[own] = lastFetchTime_;
            }
        };
        for (const auto &e : merged_) {
            markOwn(e.primaryOwner);
            markOwn(e.tempOwner);
            markOwn(e.solarOwner);
            markOwn(e.windOwner);
            markOwn(e.pressureOwner);
            markOwn(e.humidityOwner);
            markOwn(e.precipOwner);
        }
    }
    for (size_t vi = 0; vi < kWeatherVarCount; ++vi) {
        varVersions_[vi].fetch_add(1, std::memory_order_acq_rel);
    }
    return true;
}

bool StationProviderPool::fetchHistory(
    const std::vector<std::string> &stationIds, WeatherVar var,
    int64_t startUtc, int64_t endUtc, const std::string &cacheDir,
    std::vector<DataPoint> &outHistory, std::function<void(float)> progressCb,
    const std::atomic<bool> *cancelFlag) {
    outHistory.clear();
    if (stationIds.empty() || endUtc < startUtc) return false;

    std::vector<std::shared_ptr<IStationProvider>> providersCopy;
    std::vector<std::vector<std::string>> routed;
    size_t totalRouted = 0;

    {
        std::lock_guard<std::mutex> lock(mutex_);
        providersCopy = providers_;
        routed.resize(providersCopy.size());

        std::unordered_map<std::string, size_t> varOwner;
        varOwner.reserve(merged_.size() * 2);
        for (const auto &entry : merged_) {
            size_t own = providersCopy.size();
            switch (var) {
            case WeatherVar::Temperature:
                own = entry.tempOwner;
                break;
            case WeatherVar::SolarGhi:
                own = entry.solarOwner;
                break;
            case WeatherVar::WindSpeed:
                own = entry.windOwner;
                break;
            case WeatherVar::Pressure:
                own = entry.pressureOwner;
                break;
            case WeatherVar::Humidity:
                own = entry.humidityOwner;
                break;
            case WeatherVar::Precip:
                own = entry.precipOwner;
                break;
            }
            if (!entry.obs.stationId.empty()) {
                varOwner.emplace(entry.obs.stationId, own);
            }
            if (!entry.tempStationId.empty()) {
                varOwner.emplace(entry.tempStationId, own);
            }
            if (!entry.solarStationId.empty()) {
                varOwner.emplace(entry.solarStationId, own);
            }
            if (!entry.windStationId.empty()) {
                varOwner.emplace(entry.windStationId, own);
            }
            if (!entry.pressureStationId.empty()) {
                varOwner.emplace(entry.pressureStationId, own);
            }
            if (!entry.humidityStationId.empty()) {
                varOwner.emplace(entry.humidityStationId, own);
            }
            if (!entry.precipStationId.empty()) {
                varOwner.emplace(entry.precipStationId, own);
            }
        }

        for (const auto &sid : stationIds) {
            size_t owner = providersCopy.size();
            if (const auto it = varOwner.find(sid);
                it != varOwner.end() && it->second < providersCopy.size()) {
                owner = it->second;
            } else if (const auto sit = stationOwner_.find(sid);
                       sit != stationOwner_.end() &&
                       sit->second < providersCopy.size()) {
                owner = sit->second;
            } else {
                continue;
            }
            if (owner < providersCopy.size() && providersCopy[owner]) {
                routed[owner].push_back(sid);
                ++totalRouted;
            }
        }
    }

    if (totalRouted == 0) return false;

    std::vector<size_t> activeProvs;
    activeProvs.reserve(providersCopy.size());
    for (size_t pi = 0; pi < providersCopy.size(); ++pi) {
        if (!routed[pi].empty() && providersCopy[pi]) {
            activeProvs.push_back(pi);
        }
    }

    std::vector<std::vector<DataPoint>> perProvOut(activeProvs.size());
    std::atomic<size_t> completed{0};
    std::mutex cbMutex;
    runBounded(activeProvs.size(), 4, [&](size_t idx) {
        if (cancelFlag && cancelFlag->load(std::memory_order_acquire)) {
            return;
        }
        const size_t pi = activeProvs[idx];
        const size_t groupSz = routed[pi].size();
        auto &sub = perProvOut[idx];
        providersCopy[pi]->fetchHistory(
            routed[pi], var, startUtc, endUtc, cacheDir, sub, [&](float p) {
                if (progressCb) {
                    std::lock_guard<std::mutex> lock(cbMutex);
                    const size_t comp =
                        completed.load(std::memory_order_relaxed);
                    const float overall =
                        (static_cast<float>(comp) +
                         p * static_cast<float>(groupSz)) /
                        static_cast<float>(totalRouted);
                    progressCb(std::clamp(overall, 0.0f, 1.0f));
                }
            });
        const uint8_t qTier =
            static_cast<uint8_t>(providersCopy[pi]->qualityTier());
        const double defStd = providersCopy[pi]->defaultNoiseStd(var);
        const double defNoiseVar = defStd * defStd;
        for (auto &dp : sub) {
            dp.qualityTier = qTier;
            if (dp.noiseVar <= 0.0) {
                dp.noiseVar = defNoiseVar;
            }
        }
        completed.fetch_add(groupSz, std::memory_order_relaxed);
    });

    for (auto &sub : perProvOut) {
        outHistory.insert(outHistory.end(),
                          std::make_move_iterator(sub.begin()),
                          std::make_move_iterator(sub.end()));
    }

    if (progressCb) progressCb(1.0f);

    std::sort(outHistory.begin(), outHistory.end(),
              [](const DataPoint &a, const DataPoint &b) {
                  if (a.timestampSec != b.timestampSec) {
                      return a.timestampSec < b.timestampSec;
                  }
                  return a.stationId < b.stationId;
              });

    return !outHistory.empty();
}

std::string StationProviderPool::sourceSummary(WeatherVar var) const {
    std::lock_guard<std::mutex> lock(mutex_);
    std::vector<size_t> counts(providers_.size(), 0);
    for (const auto &entry : merged_) {
        size_t owner = SIZE_MAX;
        switch (var) {
        case WeatherVar::Temperature:
            owner = entry.tempOwner;
            break;
        case WeatherVar::SolarGhi:
            owner = entry.solarOwner;
            break;
        case WeatherVar::WindSpeed:
            owner = entry.windOwner;
            break;
        case WeatherVar::Pressure:
            owner = entry.pressureOwner;
            break;
        case WeatherVar::Humidity:
            owner = entry.humidityOwner;
            break;
        case WeatherVar::Precip:
            owner = entry.precipOwner;
            break;
        }
        if (owner < counts.size()) ++counts[owner];
    }

    std::string out;
    for (size_t i = 0; i < providers_.size(); ++i) {
        if (counts[i] == 0 || !providers_[i]) continue;
        if (!out.empty()) out += " + ";
        out += std::to_string(counts[i]) + " " + providers_[i]->name();
    }
    return out;
}

size_t StationProviderPool::totalStations() const {
    std::lock_guard<std::mutex> lock(mutex_);
    return merged_.size();
}

size_t StationProviderPool::providerCount() const {
    std::lock_guard<std::mutex> lock(mutex_);
    return providers_.size();
}

DatasetDisplayConfig MultiVarDataset::configForVariable(WeatherVar var) {
    DatasetDisplayConfig cfg;
    switch (var) {
    case WeatherVar::Temperature:
        cfg.id = "temp_obs";
        cfg.name = "Temperature (Ground Stations)";
        cfg.unit = "°C";
        cfg.minVal = -30.0;
        cfg.maxVal = 45.0;
        cfg.uncertaintyFadeScale = 5.0;
        cfg.useElevationPrior = true;
        cfg.priorLapsePerKm = -6.5;
        cfg.priorLapseStdPerKm = 4.0;
        cfg.useLatitudeBaseline = true;
        break;
    case WeatherVar::SolarGhi:
        cfg.id = "solar_ghi";
        cfg.name = "Solar Irradiance (GHI)";
        cfg.unit = "W/m2";
        cfg.minVal = 0.0;
        cfg.maxVal = 1000.0;
        cfg.uncertaintyFadeScale = 120.0;
        cfg.useElevationPrior = false;
        cfg.priorLapsePerKm = 0.0;
        cfg.priorLapseStdPerKm = 0.0;
        cfg.useLatitudeBaseline = false;
        break;
    case WeatherVar::WindSpeed:
        cfg.id = "wind_speed";
        cfg.name = "Wind Speed (Surface)";
        cfg.unit = "m/s";
        cfg.minVal = 0.0;
        cfg.maxVal = 22.0;
        cfg.uncertaintyFadeScale = 3.5;
        cfg.useElevationPrior = false;
        cfg.priorLapsePerKm = 0.0;
        cfg.priorLapseStdPerKm = 0.0;
        cfg.useLatitudeBaseline = false;
        break;
    case WeatherVar::Pressure:
        cfg.id = "pressure_mslp";
        cfg.name = "Atmospheric Pressure (MSLP)";
        cfg.unit = "hPa";
        cfg.minVal = 975.0;
        cfg.maxVal = 1040.0;
        cfg.uncertaintyFadeScale = 4.0;
        cfg.useElevationPrior = false;
        cfg.priorLapsePerKm = 0.0;
        cfg.priorLapseStdPerKm = 0.0;
        cfg.useLatitudeBaseline = false;
        break;
    case WeatherVar::Humidity:
        cfg.id = "humidity_rh";
        cfg.name = "Relative Humidity (Surface)";
        cfg.unit = "%";
        cfg.minVal = 0.0;
        cfg.maxVal = 100.0;
        cfg.uncertaintyFadeScale = 15.0;
        cfg.useElevationPrior = false;
        cfg.priorLapsePerKm = 0.0;
        cfg.priorLapseStdPerKm = 0.0;
        cfg.useLatitudeBaseline = false;
        break;
    case WeatherVar::Precip:
        cfg.id = "precip_rate";
        cfg.name = "Precipitation Rate";
        cfg.unit = "mm/h";
        cfg.minVal = 0.0;
        cfg.maxVal = 15.0;
        cfg.uncertaintyFadeScale = 2.0;
        cfg.useElevationPrior = false;
        cfg.priorLapsePerKm = 0.0;
        cfg.priorLapseStdPerKm = 0.0;
        cfg.useLatitudeBaseline = false;
        break;
    }
    return cfg;
}

MultiVarDataset::MultiVarDataset(std::shared_ptr<StationProviderPool> pool,
                                 WeatherVar var)
    : pool_(std::move(pool)), var_(var), cfg_(configForVariable(var)) {}

bool MultiVarDataset::fetchOrUpdate(const std::string &cacheDir) {
    if (!pool_) return false;
    pool_->fetchAllLatest(cacheDir, false);
    pool_->extractVariable(var_, points_);
    return !points_.empty();
}

bool MultiVarDataset::fetchStationHistory(
    const std::vector<std::string> &stationIds, int64_t startUtc,
    int64_t endUtc, const std::string &cacheDir,
    std::vector<DataPoint> &outHistory, std::function<void(float)> progressCb) {
    if (!pool_) return false;
    return pool_->fetchHistory(stationIds, var_, startUtc, endUtc, cacheDir,
                               outHistory, std::move(progressCb));
}

bool MultiVarDataset::fetchViewportGrid(double minLat, double maxLat,
                                        double minLon, double maxLon,
                                        const std::string &cacheDir,
                                        std::vector<DataPoint> &outPoints) {
    if (!pool_) return false;
    return pool_->fetchViewportFor(GeoBounds{minLat, maxLat, minLon, maxLon},
                                   cacheDir, var_, outPoints);
}

std::string MultiVarDataset::sourceSummary() const {
    return pool_ ? pool_->sourceSummary(var_) : std::string{};
}
