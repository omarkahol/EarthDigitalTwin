#include "dem_covariates.hpp"

#include <algorithm>
#include <cmath>

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kDegToRad = kPi / 180.0;
constexpr double kRadToDeg = 180.0 / kPi;
constexpr double kEarthRadiusM = 6371000.0;
constexpr double kMaxShelterRad = 0.5; // ~28.6 deg clamp

double wrapLonDeg(double lonDeg) {
    double lon = std::fmod(lonDeg + 180.0, 360.0);
    if (lon < 0.0) {
        lon += 360.0;
    }
    return lon - 180.0;
}

} // namespace

DemTerrainFeatures computeTerrainFeaturesFromSampler(
    double latDeg, double lonDeg,
    const std::function<double(double, double)> &sampleElevM) {
    DemTerrainFeatures out{};
    if (!sampleElevM || !std::isfinite(latDeg) || !std::isfinite(lonDeg)) {
        return out;
    }

    const double z0 = sampleElevM(latDeg, lonDeg);
    if (!std::isfinite(z0)) {
        return out;
    }

    const double clampedLat = std::clamp(latDeg, -89.5, 89.5);
    const double cosLat = std::max(0.05, std::cos(clampedLat * kDegToRad));
    const double degPerMeterLat = kRadToDeg / kEarthRadiusM;
    const double degPerMeterLon = kRadToDeg / (kEarthRadiusM * cosLat);

    // 4-radius multi-scale stencil: 1000 m and 2000 m compute TPI (annulus
    // weighted: 1/3 for 1 km, 2/3 for 2 km) and all 4 radii contribute to
    // the 8-sector directional upwind horizon angle.
    constexpr double kRadiiM[4] = {500.0, 1000.0, 2000.0, 3000.0};
    constexpr double kTpiWeights[4] = {0.0, 1.0 / 3.0, 2.0 / 3.0, 0.0};

    double tpiWeightedSum = 0.0;
    double tpiWeightTotal = 0.0;
    double shelterSum = 0.0;

    for (size_t s = 0; s < 8; ++s) {
        const double azRad = static_cast<double>(s) * (0.25 * kPi);
        const double dirN = std::cos(azRad);
        const double dirE = std::sin(azRad);

        double maxAngleRad = -kMaxShelterRad;
        bool sectorValid = false;

        for (size_t ri = 0; ri < 4; ++ri) {
            const double distM = kRadiiM[ri];
            const double sLat =
                std::clamp(clampedLat + distM * dirN * degPerMeterLat,
                           -89.9, 89.9);
            const double sLon =
                wrapLonDeg(lonDeg + distM * dirE * degPerMeterLon);
            const double zS = sampleElevM(sLat, sLon);
            if (!std::isfinite(zS)) {
                continue;
            }

            if (kTpiWeights[ri] > 0.0) {
                tpiWeightedSum += kTpiWeights[ri] * zS;
                tpiWeightTotal += kTpiWeights[ri];
            }

            const double ang = std::atan2(zS - z0, distM);
            if (!sectorValid || ang > maxAngleRad) {
                maxAngleRad = ang;
                sectorValid = true;
            }
        }

        const double clampedShelter =
            sectorValid ? std::clamp(maxAngleRad, -kMaxShelterRad,
                                     kMaxShelterRad)
                        : 0.0;
        out.upwindShelterRad[s] = clampedShelter;
        shelterSum += clampedShelter;
    }

    if (tpiWeightTotal > 0.0) {
        const double meanRingElevM = tpiWeightedSum / tpiWeightTotal;
        out.tpiKm = (z0 - meanRingElevM) * 1e-3;
    } else {
        out.tpiKm = 0.0;
    }

    out.isoExposureRad = -shelterSum / 8.0;
    out.valid = std::isfinite(out.tpiKm) && std::isfinite(out.isoExposureRad);
    return out;
}

double directionalExposureRad(const DemTerrainFeatures &features,
                              double windFromDeg) {
    if (!features.valid) {
        return 0.0;
    }
    if (!std::isfinite(windFromDeg)) {
        return features.isoExposureRad;
    }

    double deg = std::fmod(windFromDeg, 360.0);
    if (deg < 0.0) {
        deg += 360.0;
    }

    const double sectorF = deg / 45.0;
    const size_t i0 = static_cast<size_t>(std::floor(sectorF)) % 8;
    const size_t i1 = (i0 + 1) % 8;
    const double frac = sectorF - std::floor(sectorF);

    const double shelter =
        features.upwindShelterRad[i0] * (1.0 - frac) +
        features.upwindShelterRad[i1] * frac;
    return -shelter;
}

DemCovariateCache::DemCovariateCache(size_t maxEntries)
    : maxEntries_(std::max<size_t>(1, maxEntries)) {}

uint64_t DemCovariateCache::quantizeKey(double latDeg, double lonDeg,
                                        uint8_t zoom) {
    const double cLat = std::clamp(latDeg, -90.0, 90.0);
    const double cLon = wrapLonDeg(lonDeg);
    const int64_t qLat = std::llround(cLat * 1000.0) + 90000;
    const int64_t qLon = std::llround(cLon * 1000.0) + 180000;
    const uint64_t uLat = static_cast<uint64_t>(std::clamp<int64_t>(qLat, 0, 180000));
    const uint64_t uLon = static_cast<uint64_t>(std::clamp<int64_t>(qLon, 0, 360000));
    return (static_cast<uint64_t>(zoom) << 56) | (uLat << 28) | uLon;
}

DemTerrainFeatures DemCovariateCache::getOrCompute(
    double latDeg, double lonDeg, uint8_t zoom,
    const std::function<DemTerrainFeatures()> &computeFn) {
    if (!std::isfinite(latDeg) || !std::isfinite(lonDeg)) {
        return DemTerrainFeatures{};
    }

    const uint64_t key = quantizeKey(latDeg, lonDeg, zoom);
    {
        std::lock_guard<std::mutex> lock(mutex_);
        if (const auto it = cache_.find(key); it != cache_.end()) {
            lru_.splice(lru_.begin(), lru_, it->second.lruIt);
            return it->second.features;
        }
    }

    const DemTerrainFeatures computed = computeFn ? computeFn()
                                                  : DemTerrainFeatures{};

    {
        std::lock_guard<std::mutex> lock(mutex_);
        if (const auto it = cache_.find(key); it != cache_.end()) {
            lru_.splice(lru_.begin(), lru_, it->second.lruIt);
            return it->second.features;
        }
        if (cache_.size() >= maxEntries_ && !lru_.empty()) {
            const uint64_t oldest = lru_.back();
            lru_.pop_back();
            cache_.erase(oldest);
        }
        lru_.push_front(key);
        cache_.emplace(key, Entry{computed, lru_.begin()});
    }
    return computed;
}

void DemCovariateCache::clear() {
    std::lock_guard<std::mutex> lock(mutex_);
    cache_.clear();
    lru_.clear();
}

size_t DemCovariateCache::size() const {
    std::lock_guard<std::mutex> lock(mutex_);
    return cache_.size();
}
