#include "chelsa_baseline.hpp"

#include <algorithm>
#include <cmath>
#include <ctime>
#include <iomanip>
#include <sstream>

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kDegToRad = kPi / 180.0;

// Mid-month day-of-year centers for Jan..Dec (1-indexed DOY).
constexpr double kMonthCenterDoy[12] = {
    15.5, 45.0, 74.5, 105.0, 135.5, 166.0,
    196.5, 227.5, 258.0, 288.5, 319.0, 349.5,
};

} // namespace

ChelsaBaseline::ChelsaBaseline(std::string cacheDir)
    : cacheDir_(std::move(cacheDir)) {
    for (auto &st : initState_) {
        st.store(0, std::memory_order_relaxed);
    }
}

std::string ChelsaBaseline::monthUrl(int month1to12) {
    const int m = std::clamp(month1to12, 1, 12);
    std::ostringstream oss;
    oss << "https://os.zhdk.cloud.switch.ch/chelsav2/GLOBAL/climatologies/"
           "1981-2010/tas/CHELSA_tas_"
        << std::setw(2) << std::setfill('0') << m << "_1981-2010_V.2.1.tif";
    return oss.str();
}

int ChelsaBaseline::dayOfYearFromTimestamp(int64_t timestampSec) {
    const std::time_t tt = static_cast<std::time_t>(timestampSec);
    std::tm utc{};
    gmtime_r(&tt, &utc);
    return std::clamp(utc.tm_yday + 1, 1, 366);
}

double ChelsaBaseline::fallbackTempC(double latDeg, double elevM) {
    return -15.0 + 42.0 * std::cos(latDeg * kDegToRad) - 6.5 * (elevM * 1e-3);
}

double ChelsaBaseline::diurnalOffsetC(double latDeg, double lonDeg,
                                      int64_t timestampSec, double elevM) {
    const int64_t secInDay = ((timestampSec % 86400) + 86400) % 86400;
    const double utcHours = static_cast<double>(secInDay) / 3600.0;
    double lstHours = std::fmod(utcHours + lonDeg / 15.0, 24.0);
    if (lstHours < 0.0) {
        lstHours += 24.0;
    }

    // Peak at ~14:30 local solar time, zero-mean over 24h.
    const double phase = 2.0 * kPi * (lstHours - 14.5) / 24.0;
    const double cosLat =
        std::max(0.0, std::cos(std::clamp(latDeg, -90.0, 90.0) * kDegToRad));

    // Seasonal solar factor: attenuates diurnal amplitude in polar winter.
    const int doy = dayOfYearFromTimestamp(timestampSec);
    const double declRad =
        23.44 * kDegToRad *
        std::sin(2.0 * kPi * (static_cast<double>(doy) - 81.0) / 365.0);
    const double latRad = std::clamp(latDeg, -90.0, 90.0) * kDegToRad;
    const double sinNoon = std::sin(latRad) * std::sin(declRad) +
                           std::cos(latRad) * std::cos(declRad);
    const double seasonFactor = std::clamp(0.4 + 0.6 * sinNoon, 0.1, 1.0);

    // Mild elevation attenuation of diurnal range.
    const double elevFactor =
        1.0 - 0.08 * std::clamp(elevM * 1e-3, 0.0, 4.0);

    const double halfAmpC =
        4.5 * std::pow(cosLat, 0.65) * seasonFactor * elevFactor;
    return halfAmpC * std::cos(phase);
}

double ChelsaBaseline::subgridLapseAdjustmentC(double elevM, double refElevM,
                                               double lapsePerKm) {
    return std::clamp(lapsePerKm * (elevM - refElevM) * 1e-3, -25.0, 25.0);
}

bool ChelsaBaseline::ensureMonthOpen(int idx) const {
    int st = initState_[idx].load(std::memory_order_acquire);
    if (st == 0) {
        std::lock_guard<std::mutex> lock(initMutexes_[idx]);
        st = initState_[idx].load(std::memory_order_relaxed);
        if (st == 0) {
            readers_[idx].setExtraNoData(65535.0);
            const bool ok = readers_[idx].open(monthUrl(idx + 1), cacheDir_);
            st = ok ? 1 : -1;
            initState_[idx].store(st, std::memory_order_release);
        }
    }
    return st == 1;
}

bool ChelsaBaseline::sampleMonthC(int monthIndex0to11, double latDeg,
                                  double lonDeg, bool coarseOnly,
                                  double &outTempC) const {
    const int idx = std::clamp(monthIndex0to11, 0, 11);
    if (!ensureMonthOpen(idx)) {
        return false;
    }

    double raw = 0.0;
    bool ok = coarseOnly ? readers_[idx].sampleRawCoarse(latDeg, lonDeg, raw)
                         : readers_[idx].sampleRaw(latDeg, lonDeg, raw);
    if (!ok && !coarseOnly) {
        ok = readers_[idx].sampleRawCoarse(latDeg, lonDeg, raw);
    }
    if (!ok || raw >= 65534.5) {
        return false;
    }
    const double tempC = raw * 0.1 - 273.15;
    if (!std::isfinite(tempC) || tempC < -100.0 || tempC > 70.0) {
        return false;
    }
    outTempC = tempC;
    return true;
}

double ChelsaBaseline::sampleInternal(double latDeg, double lonDeg,
                                      int dayOfYear, double elevM,
                                      bool coarseOnly) const {
    double doy = static_cast<double>(std::clamp(dayOfYear, 1, 366));
    if (doy > 365.0) {
        doy = 365.0;
    }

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

    double t0 = 0.0;
    double t1 = 0.0;
    const bool ok0 = sampleMonthC(m0, latDeg, lonDeg, coarseOnly, t0);
    const bool ok1 = sampleMonthC(m1, latDeg, lonDeg, coarseOnly, t1);

    if (ok0 && ok1) {
        return (1.0 - w) * t0 + w * t1;
    }
    if (ok0) {
        return t0;
    }
    if (ok1) {
        return t1;
    }
    return fallbackTempC(latDeg, elevM);
}

double ChelsaBaseline::sample(double latDeg, double lonDeg, int dayOfYear,
                              double elevM) const {
    return sampleInternal(latDeg, lonDeg, dayOfYear, elevM, false);
}

double ChelsaBaseline::sampleAtTimestamp(double latDeg, double lonDeg,
                                         int64_t timestampSec,
                                         double elevM) const {
    return sample(latDeg, lonDeg, dayOfYearFromTimestamp(timestampSec), elevM) +
           diurnalOffsetC(latDeg, lonDeg, timestampSec, elevM);
}

double ChelsaBaseline::sampleCoarse(double latDeg, double lonDeg,
                                    int dayOfYear, double elevM) const {
    return sampleInternal(latDeg, lonDeg, dayOfYear, elevM, true);
}

double ChelsaBaseline::sampleCoarseAtTimestamp(double latDeg, double lonDeg,
                                               int64_t timestampSec,
                                               double elevM) const {
    return sampleCoarse(latDeg, lonDeg, dayOfYearFromTimestamp(timestampSec),
                        elevM) +
           diurnalOffsetC(latDeg, lonDeg, timestampSec, elevM);
}
