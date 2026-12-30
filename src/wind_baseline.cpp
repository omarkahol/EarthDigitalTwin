#include "wind_baseline.hpp"

#include "chelsa_baseline.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>

namespace {

constexpr double kZ95 = 1.95996398454005423552;

constexpr double kMonthCenterDoy[12] = {
    15.5, 45.0, 74.5, 105.0, 135.5, 166.0,
    196.5, 227.5, 258.0, 288.5, 319.0, 349.5,
};

} // namespace

WindBaseline::WindBaseline(std::string cacheDir)
    : cacheDir_(std::move(cacheDir)) {
    for (auto &st : initState_) {
        st.store(0, std::memory_order_relaxed);
    }
}

void WindBaseline::setCustomGeoTiffs(const std::string &u10mUrlOrPath,
                                     const std::string &u100mUrlOrPath) {
    if (!u10mUrlOrPath.empty()) {
        custom10m_.open(u10mUrlOrPath, cacheDir_);
    }
    if (!u100mUrlOrPath.empty()) {
        custom100m_.open(u100mUrlOrPath, cacheDir_);
    }
}

std::string WindBaseline::chelsaWindMonthUrl(int month1to12) {
    const int m = std::clamp(month1to12, 1, 12);
    std::ostringstream oss;
    oss << "https://os.zhdk.cloud.switch.ch/chelsav2/GLOBAL/climatologies/"
           "1981-2010/sfcWind/CHELSA_sfcWind_"
        << std::setw(2) << std::setfill('0') << m << "_1981-2010_V.2.1.tif";
    return oss.str();
}

double WindBaseline::fallbackWind10m(double elevM) {
    return std::max(0.5, 3.5 + 1.5 * std::max(0.0, elevM * 1e-3));
}

double WindBaseline::shear10mTo100m(double u10m, double elevM) {
    const double elevKm = std::max(0.0, elevM * 1e-3);
    const double alpha = std::clamp(0.143 - 0.015 * elevKm, 0.08, 0.16);
    return std::max(0.5, u10m) * std::pow(10.0, alpha);
}

bool WindBaseline::ensureMonthOpen(int idx) const {
    int st = initState_[idx].load(std::memory_order_acquire);
    if (st == 0) {
        std::lock_guard<std::mutex> lock(initMutexes_[idx]);
        st = initState_[idx].load(std::memory_order_relaxed);
        if (st == 0) {
            chelsaReaders_[idx].setExtraNoData(65535.0);
            const bool ok = chelsaReaders_[idx].open(
                chelsaWindMonthUrl(idx + 1), cacheDir_);
            st = ok ? 1 : -1;
            initState_[idx].store(st, std::memory_order_release);
        }
    }
    return st == 1;
}

bool WindBaseline::sampleChelsaMonthMs(int monthIndex0to11, double latDeg,
                                       double lonDeg, bool coarseOnly,
                                       double &outMs) const {
    const int idx = std::clamp(monthIndex0to11, 0, 11);
    if (!ensureMonthOpen(idx)) {
        return false;
    }

    double raw = 0.0;
    bool ok = false;
    if (coarseOnly) {
        ok = chelsaReaders_[idx].sampleRawCoarse(latDeg, lonDeg, raw);
    } else {
        double distPx = 0.0;
        ok = chelsaReaders_[idx].sampleRawWithDist(latDeg, lonDeg, raw, distPx);
        if (ok && distPx > 0.01) {
            // Smoothly blend coastal/nearshore water band (0..4 km offshore)
            // into the C^1-smooth diffused coarse overview so coastlines have
            // zero seams or blocky transitions.
            double rawCoarse = 0.0;
            if (chelsaReaders_[idx].sampleRawCoarse(latDeg, lonDeg, rawCoarse)) {
                const double t = std::clamp(distPx / 4.0, 0.0, 1.0);
                const double s = t * t * (3.0 - 2.0 * t);
                raw = (1.0 - s) * raw + s * rawCoarse;
            }
        } else if (!ok) {
            ok = chelsaReaders_[idx].sampleRawCoarse(latDeg, lonDeg, raw);
        }
    }
    if (!ok || raw >= 65534.5) {
        return false;
    }
    const double ms = raw * 0.001;
    if (!std::isfinite(ms) || ms < 0.0 || ms > 60.0) {
        return false;
    }
    outMs = std::max(0.5, ms);
    return true;
}

double WindBaseline::sample10mInternal(double latDeg, double lonDeg,
                                       int dayOfYear, double elevM,
                                       bool coarseOnly) const {
    if (custom10m_.isOpen()) {
        double v = 0.0;
        const bool ok = coarseOnly ? custom10m_.sampleCoarse(latDeg, lonDeg, v)
                                   : custom10m_.sample(latDeg, lonDeg, v);
        if (ok && v > 0.0 && v < 60.0) {
            return std::max(0.5, v);
        }
    }

    double doy = static_cast<double>(std::clamp(dayOfYear, 1, 365));
    int m0 = 11;
    int m1 = 0;
    double w = 0.0;
    if (doy < kMonthCenterDoy[0]) {
        m0 = 11;
        m1 = 0;
        const double span = (365.0 - kMonthCenterDoy[11]) + kMonthCenterDoy[0];
        w = (doy + (365.0 - kMonthCenterDoy[11])) / span;
    } else if (doy >= kMonthCenterDoy[11]) {
        m0 = 11;
        m1 = 0;
        const double span = (365.0 - kMonthCenterDoy[11]) + kMonthCenterDoy[0];
        w = (doy - kMonthCenterDoy[11]) / span;
    } else {
        for (int i = 0; i < 11; ++i) {
            if (doy >= kMonthCenterDoy[i] && doy < kMonthCenterDoy[i + 1]) {
                m0 = i;
                m1 = i + 1;
                w = (doy - kMonthCenterDoy[i]) /
                    (kMonthCenterDoy[i + 1] - kMonthCenterDoy[i]);
                break;
            }
        }
    }
    w = std::clamp(w, 0.0, 1.0);

    double w0 = 0.0;
    double w1 = 0.0;
    const bool ok0 = sampleChelsaMonthMs(m0, latDeg, lonDeg, coarseOnly, w0);
    const bool ok1 = sampleChelsaMonthMs(m1, latDeg, lonDeg, coarseOnly, w1);

    if (ok0 && ok1) {
        return (1.0 - w) * w0 + w * w1;
    }
    if (ok0) {
        return w0;
    }
    if (ok1) {
        return w1;
    }
    return fallbackWind10m(elevM);
}

double WindBaseline::sample10m(double latDeg, double lonDeg, int dayOfYear,
                               double elevM) const {
    return sample10mInternal(latDeg, lonDeg, dayOfYear, elevM, false);
}

double WindBaseline::sample100m(double latDeg, double lonDeg, int dayOfYear,
                                double elevM) const {
    if (custom100m_.isOpen()) {
        double v = 0.0;
        if (custom100m_.sample(latDeg, lonDeg, v) && v > 0.0 && v < 80.0) {
            return std::max(0.5, v);
        }
    }
    const double u10 = sample10m(latDeg, lonDeg, dayOfYear, elevM);
    return shear10mTo100m(u10, elevM);
}

double WindBaseline::sample10mCoarse(double latDeg, double lonDeg,
                                     int dayOfYear, double elevM) const {
    return sample10mInternal(latDeg, lonDeg, dayOfYear, elevM, true);
}

double WindBaseline::sample100mCoarse(double latDeg, double lonDeg,
                                      int dayOfYear, double elevM) const {
    if (custom100m_.isOpen()) {
        double v = 0.0;
        if (custom100m_.sampleCoarse(latDeg, lonDeg, v) && v > 0.0 &&
            v < 80.0) {
            return std::max(0.5, v);
        }
    }
    const double u10 = sample10mCoarse(latDeg, lonDeg, dayOfYear, elevM);
    return shear10mTo100m(u10, elevM);
}

double WindBaseline::sample10mAtTimestamp(double latDeg, double lonDeg,
                                          int64_t timestampSec,
                                          double elevM) const {
    return sample10m(latDeg, lonDeg,
                     ChelsaBaseline::dayOfYearFromTimestamp(timestampSec),
                     elevM);
}

double WindBaseline::sample100mAtTimestamp(double latDeg, double lonDeg,
                                           int64_t timestampSec,
                                           double elevM) const {
    return sample100m(latDeg, lonDeg,
                      ChelsaBaseline::dayOfYearFromTimestamp(timestampSec),
                      elevM);
}

double WindBaseline::sample10mCoarseAtTimestamp(double latDeg, double lonDeg,
                                                int64_t timestampSec,
                                                double elevM) const {
    return sample10mCoarse(
        latDeg, lonDeg, ChelsaBaseline::dayOfYearFromTimestamp(timestampSec),
        elevM);
}

double WindBaseline::sample100mCoarseAtTimestamp(double latDeg, double lonDeg,
                                                 int64_t timestampSec,
                                                 double elevM) const {
    return sample100mCoarse(
        latDeg, lonDeg, ChelsaBaseline::dayOfYearFromTimestamp(timestampSec),
        elevM);
}

double WindBaseline::toLogRatio(double obsMs, double base10m) {
    return std::log((std::max(obsMs, 0.0) + kLogRatioEpsMs) /
                    std::max(base10m, 0.5));
}

WindReconstruction WindBaseline::fromLogRatio(double rMean, double rStd,
                                              double base10m, double base100m,
                                              bool extrapolate100m) {
    const double safeBase10 = std::max(base10m, 0.5);
    const double uTarget =
        std::max(extrapolate100m ? base100m : base10m, 0.5);
    const double s = std::max(0.0, rStd);
    // Invert the +kLogRatioEpsMs regularization offset from toLogRatio() so
    // calm wind regimes do not incur a positive bias or variance explosion.
    const double offsetTarget = kLogRatioEpsMs * (uTarget / safeBase10);

    WindReconstruction out;
    const double rawMean = uTarget * std::exp(rMean + 0.5 * s * s);
    out.mean = std::max(0.0, rawMean - offsetTarget);
    out.stdDev = rawMean * std::sqrt(std::max(0.0, std::exp(s * s) - 1.0));
    out.ci95Low = std::max(0.0, uTarget * std::exp(rMean - kZ95 * s) - offsetTarget);
    out.ci95High = std::max(0.0, uTarget * std::exp(rMean + kZ95 * s) - offsetTarget);
    return out;
}
