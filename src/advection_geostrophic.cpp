#include "advection_geostrophic.hpp"

#include "elevation.hpp"
#include "kriging_pipeline.hpp"
#include "pressure_baseline.hpp"
#include "wind_baseline.hpp"
#include "wind_vector_baseline.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <mutex>
#include <numbers>
#include <unordered_map>

namespace advection {

namespace {

constexpr double kPi = std::numbers::pi_v<double>;
constexpr double kDegToRad = kPi / 180.0;
constexpr double kRadToDeg = 180.0 / kPi;
constexpr double kEarthRadiusM = 6'371'000.0;
constexpr double kMsToKmH = 3.6;

double medianOf(std::vector<double> &vals) {
    if (vals.empty()) {
        return 0.0;
    }
    const size_t mid = vals.size() / 2;
    std::nth_element(vals.begin(),
                     vals.begin() + static_cast<std::ptrdiff_t>(mid),
                     vals.end());
    double m = vals[mid];
    if ((vals.size() & 1u) == 0u) {
        const auto maxLower = std::max_element(
            vals.begin(), vals.begin() + static_cast<std::ptrdiff_t>(mid));
        m = 0.5 * (m + *maxLower);
    }
    return m;
}

bool sampleKrigedMslpHpa(const SpatioTemporalModel &pressStm, double latDeg,
                         double lonDeg, int64_t tsSec, int minStationsUsed,
                         std::vector<KrigingSample> &winBuf,
                         double &outMslpHpa) {
    if (!pressStm.hasSensors() || !std::isfinite(latDeg) ||
        !std::isfinite(lonDeg)) {
        return false;
    }
    // Cap the temporal slice to a synoptic half-window [6h, 18h] so multi-day
    // exports with large fitted pressure timeRangeHours do not copy & sort
    // thousands of distant timestamps on every FD stencil point.
    const int64_t winSec = std::clamp<int64_t>(
        static_cast<int64_t>(1.5 * pressStm.vp.timeRangeHours * 3600.0),
        6 * 3600, 18 * 3600);
    auto itLo = std::lower_bound(
        pressStm.samples.begin(), pressStm.samples.end(), tsSec - winSec,
        [](const KrigingSample &s, int64_t v) { return s.timestampSec < v; });
    auto itHi = std::upper_bound(
        itLo, pressStm.samples.end(), tsSec + winSec,
        [](int64_t v, const KrigingSample &s) { return v < s.timestampSec; });
    winBuf.assign(itLo, itHi);
    KrigingResult res{};
    if (!winBuf.empty()) {
        res = pressStm.model.querySpatioTemporal(latDeg, lonDeg, 0.0, tsSec,
                                                 winBuf, 24);
    } else {
        res = pressStm.queryAt(latDeg, lonDeg, 0.0, tsSec, 12 * 3600, winBuf,
                               0.0);
    }
    if (!res.valid || res.stationsUsed < minStationsUsed) {
        return false;
    }
    const double baseP =
        PressureBaseline::baselineMslpHpa(latDeg, lonDeg, tsSec);
    const double mslp = baseP + res.mean;
    if (!std::isfinite(mslp) || mslp < PressureBaseline::kMinMslpHpa ||
        mslp > PressureBaseline::kMaxMslpHpa) {
        return false;
    }
    outMslpHpa = mslp;
    return true;
}

struct GeoCacheKey {
    int32_t latBin{0};
    int32_t lonBin{0};
    int64_t timeBin{0};

    bool operator==(const GeoCacheKey &o) const {
        return latBin == o.latBin && lonBin == o.lonBin &&
               timeBin == o.timeBin;
    }
};

struct GeoCacheKeyHash {
    size_t operator()(const GeoCacheKey &k) const noexcept {
        size_t h = std::hash<int32_t>{}(k.latBin);
        h ^= std::hash<int32_t>{}(k.lonBin) + 0x9e3779b97f4a7c15ULL + (h << 6) +
             (h >> 2);
        h ^= std::hash<int64_t>{}(k.timeBin) + 0x9e3779b97f4a7c15ULL +
             (h << 6) + (h >> 2);
        return h;
    }
};

struct GeoWindCache {
    std::mutex mu;
    std::unordered_map<GeoCacheKey, GeostrophicWindResult, GeoCacheKeyHash>
        entries;
    std::unordered_map<GeoCacheKey, double, GeoCacheKeyHash> base10mEntries;
};

} // namespace

glm::dvec3 advectionVelocity3DKmH(const AdvectionVelocity &adv) {
    if (!adv.enabled || !std::isfinite(adv.uMs) || !std::isfinite(adv.vMs) ||
        !std::isfinite(adv.refLatDeg) || !std::isfinite(adv.refLonDeg)) {
        return glm::dvec3(0.0);
    }
    if (adv.uMs == 0.0 && adv.vMs == 0.0) {
        return glm::dvec3(0.0);
    }

    const double latRad = std::clamp(adv.refLatDeg, -89.9, 89.9) * kDegToRad;
    const double lonRad = adv.refLonDeg * kDegToRad;
    const double sinLat = std::sin(latRad);
    const double cosLat = std::cos(latRad);
    const double sinLon = std::sin(lonRad);
    const double cosLon = std::cos(lonRad);

    // Orthonormal tangent basis matching kriging_math::latLonToUnitSphere():
    //   p(lat, lon) = (cosLat*cosLon, sinLat, -cosLat*sinLon)
    //   eE = d p / d lon / cosLat = (-sinLon, 0, -cosLon)
    //   eN = d p / d lat          = (-sinLat*cosLon, cosLat, sinLat*sinLon)
    const glm::dvec3 eE(-sinLon, 0.0, -cosLon);
    const glm::dvec3 eN(-sinLat * cosLon, cosLat, sinLat * sinLon);

    return (adv.uMs * kMsToKmH) * eE + (adv.vMs * kMsToKmH) * eN;
}

double advectedDistanceKmFast(const glm::dvec3 &a, int64_t taSec,
                              const glm::dvec3 &b, int64_t tbSec,
                              const glm::dvec3 &v3DKmH) {
    glm::dvec3 diff = kriging_math::kEarthRadiusKm * (a - b);
    if (taSec != tbSec &&
        (v3DKmH.x != 0.0 || v3DKmH.y != 0.0 || v3DKmH.z != 0.0)) {
        const double dtHr = static_cast<double>(taSec - tbSec) / 3600.0;
        diff -= dtHr * v3DKmH;
    }
    return std::sqrt(diff.x * diff.x + diff.y * diff.y + diff.z * diff.z);
}

double advectedDistanceKm(const glm::dvec3 &a, int64_t taSec,
                          const glm::dvec3 &b, int64_t tbSec,
                          const AdvectionVelocity &adv) {
    if (!adv.enabled || taSec == tbSec) {
        return kriging_math::chordalDistanceKm(a, b);
    }
    return advectedDistanceKmFast(a, taSec, b, tbSec,
                                  advectionVelocity3DKmH(adv));
}

AdvectionVelocity estimateAdvectionFromWindVec(const WindVec2 &uv,
                                               double refLatDeg,
                                               double refLonDeg,
                                               double steeringScale,
                                               double minSpeedMs,
                                               double maxSpeedMs) {
    AdvectionVelocity out{};
    if (!uv.valid || !std::isfinite(uv.u) || !std::isfinite(uv.v) ||
        !std::isfinite(refLatDeg) || !std::isfinite(refLonDeg) ||
        !std::isfinite(steeringScale)) {
        return out;
    }
    const double scale = std::clamp(steeringScale, 0.1, 2.0);
    double u = uv.u * scale;
    double v = uv.v * scale;
    const double spd = std::hypot(u, v);
    const double safeMin = std::max(0.0, minSpeedMs);
    const double safeMax = std::max(safeMin + 1e-6, maxSpeedMs);
    if (!std::isfinite(spd) || spd < safeMin) {
        return out;
    }
    if (spd > safeMax) {
        const double clampRatio = safeMax / spd;
        u *= clampRatio;
        v *= clampRatio;
    }
    out.uMs = u;
    out.vMs = v;
    out.refLatDeg = std::clamp(refLatDeg, -89.9, 89.9);
    out.refLonDeg = refLonDeg;
    out.enabled = true;
    return out;
}

AdvectionVelocity estimateAdvectionFromWindObs(
    const std::vector<WindVectorObs> &obs, double refLatDeg, double refLonDeg,
    double steeringScale, double minSpeedMs, double maxSpeedMs,
    double minCoherence) {
    if (obs.empty() || !std::isfinite(refLatDeg) || !std::isfinite(refLonDeg)) {
        return {};
    }

    std::vector<double> uVals;
    std::vector<double> vVals;
    uVals.reserve(obs.size());
    vVals.reserve(obs.size());
    double sumUnitU = 0.0;
    double sumUnitV = 0.0;

    for (const auto &o : obs) {
        if (!o.dirFromDeg.has_value()) {
            continue;
        }
        if (!WindVectorBaseline::isValidDirectionObs(o.speedMs,
                                                     *o.dirFromDeg)) {
            continue;
        }
        const WindVec2 vec =
            WindVectorBaseline::metDirSpeedToUV(*o.dirFromDeg, o.speedMs);
        if (!vec.valid) {
            continue;
        }
        const WindVec2 unit = vec.normalized();
        if (!unit.valid) {
            continue;
        }
        uVals.push_back(vec.u);
        vVals.push_back(vec.v);
        sumUnitU += unit.u;
        sumUnitV += unit.v;
    }

    if (uVals.empty()) {
        return {};
    }

    const double invN = 1.0 / static_cast<double>(uVals.size());
    const double coherence = std::hypot(sumUnitU * invN, sumUnitV * invN);
    if (!std::isfinite(coherence) || coherence < minCoherence) {
        return {};
    }

    const WindVec2 medUV{medianOf(uVals), medianOf(vVals), true};
    return estimateAdvectionFromWindVec(medUV, refLatDeg, refLonDeg,
                                        steeringScale, minSpeedMs, maxSpeedMs);
}

GeostrophicWindResult evaluateGeostrophicWindFromKriging(
    const SpatioTemporalModel &pressStm, double latDeg, double lonDeg,
    int64_t tsSec, const GeostrophicPriorConfig &cfg) {
    GeostrophicWindResult out{};
    if (!pressStm.hasSensors() || !std::isfinite(latDeg) ||
        !std::isfinite(lonDeg)) {
        return out;
    }

    const double absLat = std::abs(latDeg);
    const double minLat = std::max(0.5, cfg.minAbsLatDeg);
    const double fullLat = std::max(minLat + 0.5, cfg.fullWeightLatDeg);
    if (absLat < minLat) {
        return out;
    }

    double eqWeight = 1.0;
    if (absLat < fullLat) {
        const double t =
            std::clamp((absLat - minLat) / (fullLat - minLat), 0.0, 1.0);
        eqWeight = 0.5 * (1.0 - std::cos(kPi * t));
    }

    const double stepM = std::clamp(cfg.stepKm, 5.0, 250.0) * 1000.0;
    const double cosLat =
        std::max(0.08, std::cos(std::clamp(latDeg, -85.0, 85.0) * kDegToRad));
    const double dLat = (stepM / kEarthRadiusM) * kRadToDeg;
    const double dLon = (stepM / (kEarthRadiusM * cosLat)) * kRadToDeg;

    std::vector<KrigingSample> winBuf;
    winBuf.reserve(128);
    double pE = 0.0, pW = 0.0, pN = 0.0, pS = 0.0;
    const int minStn = std::max(1, cfg.minStationsUsed);
    if (!sampleKrigedMslpHpa(pressStm, latDeg, lonDeg + dLon, tsSec, minStn,
                             winBuf, pE) ||
        !sampleKrigedMslpHpa(pressStm, latDeg, lonDeg - dLon, tsSec, minStn,
                             winBuf, pW) ||
        !sampleKrigedMslpHpa(pressStm, std::clamp(latDeg + dLat, -89.5, 89.5),
                             lonDeg, tsSec, minStn, winBuf, pN) ||
        !sampleKrigedMslpHpa(pressStm, std::clamp(latDeg - dLat, -89.5, 89.5),
                             lonDeg, tsSec, minStn, winBuf, pS)) {
        return out;
    }

    const double dPdxPaPerM = (pE - pW) * 100.0 / (2.0 * stepM);
    const double dPdyPaPerM = (pN - pS) * 100.0 / (2.0 * stepM);
    const WindVec2 baseGeo = WindVectorBaseline::geostrophicFallbackUV(
        latDeg, dPdxPaPerM, dPdyPaPerM, cfg.airDensityKgM3, cfg.isLand);
    if (!baseGeo.valid) {
        return out;
    }

    const double defaultDrag = cfg.isLand ? 0.55 : 0.75;
    const double targetDrag =
        std::clamp(cfg.isLand ? cfg.landDragFactor : cfg.oceanDragFactor, 0.1,
                   1.2);
    const double dragScale = (targetDrag / defaultDrag) * eqWeight;

    double u = baseGeo.u * dragScale;
    double v = baseGeo.v * dragScale;
    double spd = std::hypot(u, v);
    const double maxSpd = std::max(1.0, cfg.maxSpeedMs);
    if (spd > maxSpd) {
        const double s = maxSpd / spd;
        u *= s;
        v *= s;
        spd = maxSpd;
    }

    out.uMs = u;
    out.vMs = v;
    out.speedMs = spd;
    out.dirFromDeg = WindVectorBaseline::uvToMetDirDeg(u, v);
    out.equatorialWeight = eqWeight;
    out.valid = std::isfinite(u) && std::isfinite(v) && std::isfinite(spd);
    return out;
}

std::function<double(double, double, int64_t)>
makeKrigedMslpSampler(const SpatioTemporalModel &pressStm,
                      int minStationsUsed) {
    return [&pressStm, minStn = std::max(1, minStationsUsed)](
               double latDeg, double lonDeg, int64_t tsSec) -> double {
        std::vector<KrigingSample> winBuf;
        double mslp = std::numeric_limits<double>::quiet_NaN();
        if (!sampleKrigedMslpHpa(pressStm, latDeg, lonDeg, tsSec, minStn,
                                 winBuf, mslp)) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        return mslp;
    };
}

std::function<bool(double, double, int64_t, double &)>
makeGeostrophicWindL1Callback(
    const SpatioTemporalModel &pressStm,
    const std::shared_ptr<const WindBaseline> &windBaseline,
    const std::shared_ptr<ElevationService> &elevation, double fallbackElevM,
    const GeostrophicPriorConfig &cfg) {
    if (!pressStm.hasSensors()) {
        return {};
    }
    // Thread-safe synoptic bucket cache (0.5 deg ~ 50 km matching FD stencil,
    // 3h synoptic time bucket) so multi-day exports with tens of thousands of
    // station observations execute only ~200-1,000 FD Kriging solves instead of
    // ~170,000.
    auto cache = std::make_shared<GeoWindCache>();
    return [&pressStm, windBaseline, elevation, fallbackElevM, cfg, cache](
               double latDeg, double lonDeg, int64_t tsSec,
               double &outL1) -> bool {
        if (!std::isfinite(latDeg) || !std::isfinite(lonDeg)) {
            return false;
        }
        constexpr int64_t kTimeBucketSec = 3 * 3600;
        const int64_t tBin =
            (tsSec >= 0) ? (tsSec / kTimeBucketSec)
                         : ((tsSec - kTimeBucketSec + 1) / kTimeBucketSec);
        const GeoCacheKey key{static_cast<int32_t>(std::llround(latDeg * 2.0)),
                              static_cast<int32_t>(std::llround(lonDeg * 2.0)),
                              tBin};

        GeostrophicWindResult geo{};
        bool hit = false;
        {
            std::lock_guard<std::mutex> lock(cache->mu);
            auto it = cache->entries.find(key);
            if (it != cache->entries.end()) {
                geo = it->second;
                hit = true;
            }
        }
        if (!hit) {
            const double qLat = static_cast<double>(key.latBin) * 0.5;
            const double qLon = static_cast<double>(key.lonBin) * 0.5;
            const int64_t qTs = key.timeBin * kTimeBucketSec + kTimeBucketSec / 2;
            geo = evaluateGeostrophicWindFromKriging(pressStm, qLat, qLon, qTs,
                                                     cfg);
            std::lock_guard<std::mutex> lock(cache->mu);
            cache->entries.emplace(key, geo);
        }
        if (!geo.valid) {
            return false;
        }
        // Cache climatological base10m per (~100 m station, 15-day period) so
        // 34,000+ raw wind samples only hit CHELSA/elevation ~50 times total.
        constexpr int64_t kClimBucketSec = 15 * 86400;
        const int64_t climBin =
            (tsSec >= 0) ? (tsSec / kClimBucketSec)
                         : ((tsSec - kClimBucketSec + 1) / kClimBucketSec);
        const GeoCacheKey baseKey{
            static_cast<int32_t>(std::llround(latDeg * 1000.0)),
            static_cast<int32_t>(std::llround(lonDeg * 1000.0)), climBin};
        double base10m = 0.0;
        bool baseHit = false;
        {
            std::lock_guard<std::mutex> lock(cache->mu);
            auto it = cache->base10mEntries.find(baseKey);
            if (it != cache->base10mEntries.end()) {
                base10m = it->second;
                baseHit = true;
            }
        }
        if (!baseHit) {
            const double elev = elevation
                                    ? elevation->sampleGlobal(latDeg, lonDeg)
                                    : fallbackElevM;
            base10m = windBaseline
                          ? windBaseline->sample10mAtTimestamp(latDeg, lonDeg,
                                                               tsSec, elev)
                          : WindBaseline::fallbackWind10m(elev);
            std::lock_guard<std::mutex> lock(cache->mu);
            cache->base10mEntries.emplace(baseKey, base10m);
        }
        outL1 = std::log((geo.speedMs + WindBaseline::kLogRatioEpsMs) /
                         (base10m + WindBaseline::kLogRatioEpsMs));
        return std::isfinite(outL1);
    };
}

} // namespace advection
