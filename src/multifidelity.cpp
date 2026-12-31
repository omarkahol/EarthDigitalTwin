#include "multifidelity.hpp"

#include "http_utils.hpp"
#include "mini_json.hpp"

#include <algorithm>
#include <cmath>
#include <ctime>
#include <filesystem>
#include <iomanip>
#include <sstream>

namespace fs = std::filesystem;

namespace {

double bilinearSampleGrid(const std::vector<double> &grid, int w, int h,
                          double latDeg, double lonDeg, double minLat,
                          double maxLat, double minLon, double maxLon,
                          bool wrapLon) {
    if (grid.size() != static_cast<size_t>(w * h) || w < 2 || h < 2) {
        return 0.0;
    }
    double u = (lonDeg - minLon) / (maxLon - minLon);
    double v = (latDeg - minLat) / (maxLat - minLat);
    if (wrapLon) {
        u = u - std::floor(u);
    } else {
        u = std::clamp(u, 0.0, 1.0);
    }
    v = std::clamp(v, 0.0, 1.0);

    const double fx = u * static_cast<double>(w - (wrapLon ? 0 : 1));
    const double fy = v * static_cast<double>(h - 1);
    const int x0 = static_cast<int>(std::floor(fx)) % w;
    const int x1 = wrapLon ? ((x0 + 1) % w) : std::min(w - 1, x0 + 1);
    const int y0 = std::clamp(static_cast<int>(std::floor(fy)), 0, h - 1);
    const int y1 = std::min(h - 1, y0 + 1);
    const double tx = fx - std::floor(fx);
    const double ty = fy - std::floor(fy);

    const double c00 = grid[static_cast<size_t>(y0 * w + x0)];
    const double c10 = grid[static_cast<size_t>(y0 * w + x1)];
    const double c01 = grid[static_cast<size_t>(y1 * w + x0)];
    const double c11 = grid[static_cast<size_t>(y1 * w + x1)];

    const double a = c00 + tx * (c10 - c00);
    const double b = c01 + tx * (c11 - c01);
    return a + ty * (b - a);
}

} // namespace

// ============================================================================
// GridMidFidelitySource (in-memory, zero network)
// ============================================================================

void GridMidFidelitySource::setSyntheticCoarseGrid(
    const std::vector<double> &tempC, const std::vector<double> &solarWm2,
    const std::vector<double> &windMs, int64_t timestampSec) {
    std::lock_guard<std::mutex> lock(mutex_);
    coarse_.tempC = tempC;
    coarse_.solarWm2 = solarWm2;
    coarse_.windMs = windMs;
    coarse_.timestampSec = timestampSec;
    coarse_.valid =
        (tempC.size() == static_cast<size_t>(kCoarseLon * kCoarseLat));
}

bool GridMidFidelitySource::getCoarseData(std::vector<double> &outTempC,
                                          std::vector<double> &outSolarWm2,
                                          std::vector<double> &outWindMs,
                                          int64_t &outTimestampSec) const {
    std::lock_guard<std::mutex> lock(mutex_);
    if (!coarse_.valid) return false;
    outTempC = coarse_.tempC;
    outSolarWm2 = coarse_.solarWm2;
    outWindMs = coarse_.windMs;
    outTimestampSec = coarse_.timestampSec;
    return true;
}

bool GridMidFidelitySource::refreshGlobalCoarse(const std::string &) {
    std::lock_guard<std::mutex> lock(mutex_);
    return coarse_.valid;
}

bool GridMidFidelitySource::refreshViewportTile(double, double,
                                                const std::string &) {
    return false;
}

MidFidelitySample GridMidFidelitySource::sample(
    WeatherVar var, double latDeg, double lonDeg,
    int64_t /*targetTimestampSec*/) const {
    std::lock_guard<std::mutex> lock(mutex_);
    if (!coarse_.valid) return MidFidelitySample{};

    auto pickVec = [&](const CoarseGrid &grid) -> const std::vector<double> & {
        switch (var) {
        case WeatherVar::Temperature:
            return grid.tempC;
        case WeatherVar::SolarGhi:
            return grid.solarWm2;
        case WeatherVar::WindSpeed:
            return grid.windMs;
        case WeatherVar::Pressure:
        case WeatherVar::Humidity:
        case WeatherVar::Precip:
            break;
        }
        static const std::vector<double> kEmpty;
        return kEmpty;
    };

    double baseStd = 1.5;
    if (var == WeatherVar::SolarGhi) baseStd = 60.0;
    else if (var == WeatherVar::WindSpeed) baseStd = 1.2;

    const double val = bilinearSampleGrid(
        pickVec(coarse_), kCoarseLon, kCoarseLat, latDeg, lonDeg, -80.0, 80.0,
        -180.0, 180.0, true);
    return {val, baseStd * 1.4, 1.0, coarse_.timestampSec, true};
}

std::string GridMidFidelitySource::statusSummary() const {
    std::lock_guard<std::mutex> lock(mutex_);
    return coarse_.valid ? "L1 Grid (in-memory)" : "L1 Grid (empty)";
}

MidFidelitySample MidFidelitySnapshot::sampleFast(
    WeatherVar var, double latDeg, double lonDeg,
    int64_t targetTimestampSec) const {
    if (!valid || width < 2 || height < 2) return MidFidelitySample{};

    const double tauSec =
        (var == WeatherVar::SolarGhi) ? 2.0 * 3600.0 : 6.0 * 3600.0;
    const double maxAgeSec =
        (var == WeatherVar::SolarGhi) ? 6.0 * 3600.0 : 18.0 * 3600.0;
    const double dtSec = std::max(
        0.0, static_cast<double>(std::abs(targetTimestampSec - timestampSec)));
    if (dtSec >= maxAgeSec) return MidFidelitySample{};

    const std::vector<double> *grid = &tempC;
    double baseStd = 1.5 * 1.4;
    double priorStd = 4.0;
    if (var == WeatherVar::SolarGhi) {
        grid = &solarWm2;
        baseStd = 60.0 * 1.4;
        priorStd = 150.0;
    } else if (var == WeatherVar::WindSpeed) {
        grid = &windMs;
        baseStd = 1.2 * 1.4;
        priorStd = 2.5;
    }
    if (grid->size() != static_cast<size_t>(width * height)) {
        return MidFidelitySample{};
    }

    const double val = bilinearSampleGrid(*grid, width, height, latDeg, lonDeg,
                                          -80.0, 80.0, -180.0, 180.0, true);
    const double w = std::exp(-dtSec / tauSec);
    const double sd =
        std::sqrt(baseStd * baseStd + (1.0 - w * w) * priorStd * priorStd);
    return MidFidelitySample{val, sd, w, timestampSec, true};
}

void FailSafeMidFidelityStack::addSource(
    std::shared_ptr<IMidFidelitySource> source) {
    if (!source) return;
    std::lock_guard<std::mutex> lock(mutex_);
    sources_.push_back(std::move(source));
}

bool FailSafeMidFidelityStack::refreshGlobalCoarse(
    const std::string &cacheDir) {
    std::vector<std::shared_ptr<IMidFidelitySource>> copy;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        copy = sources_;
    }
    for (const auto &s : copy) {
        if (s->refreshGlobalCoarse(cacheDir)) return true;
    }
    return false;
}

bool FailSafeMidFidelityStack::refreshViewportTileIfSparse(
    double latDeg, double lonDeg, double nearestSensorKm, int sensorsInViewport,
    const std::string &cacheDir) {
    if (nearestSensorKm < 50.0 && sensorsInViewport >= 3) return false;
    std::vector<std::shared_ptr<IMidFidelitySource>> copy;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        copy = sources_;
    }
    for (const auto &s : copy) {
        if (s->refreshViewportTile(latDeg, lonDeg, cacheDir)) return true;
    }
    return false;
}

MidFidelitySample FailSafeMidFidelityStack::sample(
    WeatherVar var, double latDeg, double lonDeg,
    int64_t targetTimestampSec) const {
    std::vector<std::shared_ptr<IMidFidelitySource>> copy;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        copy = sources_;
    }
    for (const auto &s : copy) {
        MidFidelitySample m =
            s->sample(var, latDeg, lonDeg, targetTimestampSec);
        if (m.valid && m.weight > 0.0) {
            const double dtSec = std::abs(
                static_cast<double>(targetTimestampSec - m.timestampSec));
            const double maxAgeSec =
                (var == WeatherVar::SolarGhi) ? (6.0 * 3600.0) : (18.0 * 3600.0);
            if (dtSec > maxAgeSec) continue;
            const double tauSec =
                (var == WeatherVar::SolarGhi) ? (2.0 * 3600.0) : (6.0 * 3600.0);
            m.weight *= std::exp(-dtSec / tauSec);
            const double priorStd =
                (var == WeatherVar::SolarGhi)
                    ? 150.0
                    : ((var == WeatherVar::WindSpeed) ? 2.5 : 4.0);
            m.stdDev = std::sqrt(m.stdDev * m.stdDev +
                                 (1.0 - m.weight * m.weight) * priorStd *
                                     priorStd);
            return m;
        }
    }
    return MidFidelitySample{};
}

std::shared_ptr<const MidFidelitySnapshot>
FailSafeMidFidelityStack::snapshot() const {
    std::vector<std::shared_ptr<IMidFidelitySource>> copy;
    {
        std::lock_guard<std::mutex> lock(mutex_);
        copy = sources_;
    }
    for (const auto &s : copy) {
        if (auto *om = dynamic_cast<GridMidFidelitySource *>(s.get())) {
            auto snap = std::make_shared<MidFidelitySnapshot>();
            snap->width = GridMidFidelitySource::kCoarseLon;
            snap->height = GridMidFidelitySource::kCoarseLat;
            if (om->getCoarseData(snap->tempC, snap->solarWm2, snap->windMs,
                                  snap->timestampSec)) {
                snap->valid = true;
                return snap;
            }
        }
    }
    return nullptr;
}

std::string FailSafeMidFidelityStack::statusSummary() const {
    std::lock_guard<std::mutex> lock(mutex_);
    if (sources_.empty()) return "L1: none (L0+L2)";
    return sources_.front()->statusSummary();
}

// ============================================================================
// MultiFidelityEstimator
// ============================================================================

double MultiFidelityEstimator::fitEmpiricalRho(
    const std::vector<double> &l2Anomalies,
    const std::vector<double> &l1Anomalies,
    const std::vector<double> &l1Weights) {
    const size_t n = std::min({l2Anomalies.size(), l1Anomalies.size(),
                               l1Weights.size()});
    if (n < 8) return 0.0;

    // Scale-invariant ridge regression toward rho_prior = 1.0
    double sumXY = 0.0;
    double sumXX = 0.0;
    size_t validCount = 0;
    for (size_t i = 0; i < n; ++i) {
        const double w = std::clamp(l1Weights[i], 0.0, 1.0);
        if (w <= 0.05) continue;
        const double x = w * l1Anomalies[i];
        const double y = l2Anomalies[i];
        if (!std::isfinite(x) || !std::isfinite(y)) continue;
        sumXY += x * y;
        sumXX += x * x;
        ++validCount;
    }
    if (validCount < 8 || sumXX <= 1e-12) return 0.0;
    const double lambda = 4.0 * (sumXX / static_cast<double>(validCount));
    return std::clamp((lambda * 1.0 + sumXY) / (lambda + sumXX), 0.0, 1.1);
}

double MultiFidelityEstimator::fitSynopticAnomalyRho(
    const std::vector<double> &l2Residuals,
    const std::vector<double> &l1Anomalies,
    const std::vector<double> &l1Weights) {
    const size_t n =
        std::min({l2Residuals.size(), l1Anomalies.size(), l1Weights.size()});
    if (n < 8) return 0.0;

    double wSum = 0.0;
    double meanX = 0.0;
    double meanY = 0.0;
    size_t validCount = 0;
    for (size_t i = 0; i < n; ++i) {
        const double w = std::clamp(l1Weights[i], 0.0, 1.0);
        if (w <= 0.05) continue;
        const double x = l1Anomalies[i];
        const double y = l2Residuals[i];
        if (!std::isfinite(x) || !std::isfinite(y)) continue;
        wSum += w;
        meanX += w * x;
        meanY += w * y;
        ++validCount;
    }
    if (validCount < 8 || wSum <= 1e-12) return 0.0;
    meanX /= wSum;
    meanY /= wSum;

    double sumXY = 0.0;
    double sumXX = 0.0;
    for (size_t i = 0; i < n; ++i) {
        const double w = std::clamp(l1Weights[i], 0.0, 1.0);
        if (w <= 0.05) continue;
        const double x = l1Anomalies[i];
        const double y = l2Residuals[i];
        if (!std::isfinite(x) || !std::isfinite(y)) continue;
        const double dx = w * (x - meanX);
        const double dy = y - meanY;
        sumXY += dx * dy;
        sumXX += dx * dx;
    }
    if (sumXX <= 1e-12) return 0.0;
    // Scale-invariant ridge regression shrunk toward 0.0 so uncorrelated
    // synoptic series never receive an artificial positive coupling weight.
    const double lambda = 4.0 * (sumXX / static_cast<double>(validCount));
    return std::clamp(sumXY / (lambda + sumXX), 0.0, 1.0);
}

KrigingResult MultiFidelityEstimator::combine(
    double baseL0, const MidFidelitySample &l1Transformed, double rho,
    const KrigingResult &l2Residual) {
    KrigingResult out = l2Residual;
    const double w = (l1Transformed.valid && rho > 0.0)
                         ? std::clamp(l1Transformed.weight, 0.0, 1.0)
                         : 0.0;
    const double delta1 =
        (w > 0.0) ? (l1Transformed.value - baseL0) : 0.0;
    const double m1 = baseL0 + rho * w * delta1;
    // Condition L1 prior uncertainty on L2 residual contraction:
    // at/near stations l2Residual.stdDev -> 0 so condFactor -> 0;
    // far from stations it approaches 1.0 without a hardcoded distance scale.
    double condFactor = 1.0;
    if (l2Residual.valid && l2Residual.stationsUsed > 0) {
        if (l2Residual.nearestKm <= 0.0) {
            condFactor = 0.0;
        } else {
            const double s2 = std::max(0.0, l2Residual.stdDev);
            const double s1 = std::max(0.0, l1Transformed.stdDev);
            const double denom = std::sqrt(s2 * s2 + s1 * s1);
            const double varRatio =
                (denom > 1e-9) ? std::clamp(s2 / denom, 0.0, 1.0) : 0.0;
            const double distFactor =
                1.0 - std::exp(-std::max(0.0, l2Residual.nearestKm) / 100.0);
            condFactor = std::max(varRatio, distFactor);
        }
    }
    const double sigma1Cond = rho * w * condFactor * l1Transformed.stdDev;
    const double var1 = sigma1Cond * sigma1Cond;
    const double var2 = l2Residual.stdDev * l2Residual.stdDev;

    out.mean = m1 + l2Residual.mean;
    out.stdDev = std::sqrt(std::max(0.0, var1 + var2));
    out.ci95Low = out.mean - 1.9599639845400542 * out.stdDev;
    out.ci95High = out.mean + 1.9599639845400542 * out.stdDev;
    return out;
}
