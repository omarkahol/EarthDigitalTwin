#include "humidity_baseline.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <sstream>
#include <unordered_map>
#include <utility>

namespace {

// Mid-month day-of-year centers for Jan..Dec (1-indexed DOY), matching ChelsaBaseline.
constexpr double kMonthCenterDoy[12] = {
    15.5, 45.0, 74.5, 105.0, 135.5, 166.0,
    196.5, 227.5, 258.0, 288.5, 319.0, 349.5,
};

// Alduchov & Eskridge (1996) Magnus-Tetens coefficients (WMO liquid water).
constexpr double kEs0WaterHpa = 6.1094;
constexpr double kAWater = 17.625;
constexpr double kBWaterC = 243.04;

// Alduchov & Eskridge (1996) saturation vapor pressure over ice.
constexpr double kEs0IceHpa = 6.1121;
constexpr double kAIce = 22.587;
constexpr double kBIceC = 273.86;

// Molecular weight ratio of water vapor to dry air (Mv / Md).
constexpr double kEpsilonVapor = 0.62198;

} // namespace

HumidityBaseline::HumidityBaseline(
    std::string cacheDir, std::shared_ptr<const ChelsaBaseline> chelsaTemp)
    : cacheDir_(std::move(cacheDir)), chelsaTemp_(std::move(chelsaTemp)) {
    for (auto &st : initState_) {
        st.store(0, std::memory_order_relaxed);
    }
}

std::string HumidityBaseline::monthUrl(int month1to12) {
    const int m = std::clamp(month1to12, 1, 12);
    std::ostringstream oss;
    oss << "https://os.zhdk.cloud.switch.ch/chelsav2/GLOBAL/climatologies/"
           "1981-2010/hurs/CHELSA_hurs_"
        << std::setw(2) << std::setfill('0') << m << "_1981-2010_V.2.1.tif";
    return oss.str();
}

double HumidityBaseline::subgridDewPointLapseC(double elevM, double refElevM,
                                               double lapsePerKm) {
    return std::clamp(lapsePerKm * (elevM - refElevM) * 1e-3, -12.0, 12.0);
}

double HumidityBaseline::fallbackRhPct(double latDeg) {
    const double absLat = std::clamp(std::abs(latDeg), 0.0, 90.0);
    // Smooth zonal climatological RH: humid ITCZ (~78%), drier subtropical
    // descending belt (~55% around 25-30 deg), moister mid/high latitudes (~75%).
    const double subtropDip =
        23.0 * std::exp(-0.5 * std::pow((absLat - 27.0) / 11.5, 2.0));
    const double polarTaper = 3.0 * (absLat / 90.0);
    return std::clamp(78.0 - subtropDip - polarTaper, 20.0, 95.0);
}

double HumidityBaseline::fallbackDewPointC(double latDeg, double elevM) {
    const double tBase = ChelsaBaseline::fallbackTempC(latDeg, elevM);
    const double rhBase = fallbackRhPct(latDeg);
    return dewPointFromTempRh(tBase, rhBase);
}

double HumidityBaseline::satVaporPressureWaterHpa(double tempC) {
    const double t = std::clamp(tempC, -100.0, 80.0);
    const double denom = std::max(1.0, kBWaterC + t);
    return kEs0WaterHpa * std::exp((kAWater * t) / denom);
}

double HumidityBaseline::satVaporPressureIceHpa(double tempC) {
    const double t = std::clamp(tempC, -100.0, 20.0);
    const double denom = std::max(1.0, kBIceC + t);
    return kEs0IceHpa * std::exp((kAIce * t) / denom);
}

double HumidityBaseline::dewPointFromTempRh(double tempC, double rhPct) {
    const double t = std::clamp(tempC, -100.0, 80.0);
    const double rhFrac = std::clamp(rhPct, 1e-4, 100.0) * 0.01;
    const double gamma =
        std::log(rhFrac) + (kAWater * t) / std::max(1.0, kBWaterC + t);
    const double denom = std::max(1e-6, kAWater - gamma);
    return std::min(t, (kBWaterC * gamma) / denom);
}

double HumidityBaseline::frostPointFromTempRh(double tempC, double rhPct) {
    // Actual vapor pressure computed via WMO liquid-water RH convention,
    // then inverted against the ice saturation curve.
    const double rhFrac = std::clamp(rhPct, 1e-4, 100.0) * 0.01;
    const double eHpa = std::max(1e-9, rhFrac * satVaporPressureWaterHpa(tempC));
    const double alpha = std::log(eHpa / kEs0IceHpa);
    const double denom = std::max(1e-6, kAIce - alpha);
    return (kBIceC * alpha) / denom;
}

double HumidityBaseline::rhFromTempDewPoint(double tempC, double dewPointC) {
    const double tdClamped = std::min(dewPointC, tempC);
    const double esT = satVaporPressureWaterHpa(tempC);
    if (!(esT > 0.0) || !std::isfinite(esT)) {
        return 0.0;
    }
    const double esTd = satVaporPressureWaterHpa(tdClamped);
    return std::clamp(100.0 * (esTd / esT), 0.0, 100.0);
}

double HumidityBaseline::vpdHpa(double tempC, double dewPointC) {
    const double tdClamped = std::min(dewPointC, tempC);
    const double vpd =
        satVaporPressureWaterHpa(tempC) - satVaporPressureWaterHpa(tdClamped);
    return std::max(0.0, vpd);
}

double HumidityBaseline::specificHumidity(double dewPointC,
                                          double pressureHpa) {
    const double p = std::max(50.0, pressureHpa);
    const double e = satVaporPressureWaterHpa(dewPointC);
    const double denom = std::max(1.0, p - (1.0 - kEpsilonVapor) * e);
    return std::clamp((kEpsilonVapor * e) / denom, 0.0, 0.1);
}

double HumidityBaseline::standardPressureHpa(double elevM) {
    const double z = std::clamp(elevM, -500.0, 11000.0);
    return 1013.25 * std::pow(1.0 - 2.25577e-5 * z, 5.25588);
}

double HumidityBaseline::lclMeters(double tempC, double dewPointC) {
    const double tdClamped = std::min(dewPointC, tempC);
    return 125.0 * std::max(0.0, tempC - tdClamped);
}

HumidityReconstruction HumidityBaseline::reconstruct(double tempC,
                                                     double tempStdC,
                                                     double tdMeanC,
                                                     double tdStdC,
                                                     double pressureHpa,
                                                     double tempTdCorr) {
    HumidityReconstruction rec;
    rec.tempC = tempC;
    rec.dewPointC = std::min(tdMeanC, tempC);
    rec.dewPointStdC = std::max(0.0, tdStdC);

    rec.rhPct = rhFromTempDewPoint(rec.tempC, rec.dewPointC);
    rec.vpdHpa = vpdHpa(rec.tempC, rec.dewPointC);
    rec.specificHumidityKgKg = specificHumidity(rec.dewPointC, pressureHpa);
    rec.lclMeters = lclMeters(rec.tempC, rec.dewPointC);

    // First-order Gaussian error propagation in log(RH) space:
    //   ln(RH/100) = ln(e_s(Td*)) - ln(e_s(T))
    //   d ln(e_s)/dT = (a * b) / (b + T)^2
    const double sT = std::max(0.0, tempStdC);
    const double sTd = rec.dewPointStdC;
    const double rho = std::clamp(tempTdCorr, -0.95, 0.95);

    const double dTdDenom = std::max(1.0, kBWaterC + rec.dewPointC);
    const double dTDenom = std::max(1.0, kBWaterC + rec.tempC);
    const double jTd = (kAWater * kBWaterC) / (dTdDenom * dTdDenom);
    const double jT = -(kAWater * kBWaterC) / (dTDenom * dTDenom);

    const double varLogRh = std::max(
        0.0, jTd * jTd * sTd * sTd + jT * jT * sT * sT +
                 2.0 * rho * jTd * jT * sTd * sT);
    const double stdLogRh = std::sqrt(varLogRh);

    rec.rhStdPct = std::clamp(rec.rhPct * stdLogRh, 0.0, 50.0);
    rec.ci95RhLow =
        std::clamp(rec.rhPct * std::exp(-1.96 * stdLogRh), 0.0, 100.0);
    rec.ci95RhHigh =
        std::clamp(rec.rhPct * std::exp(1.96 * stdLogRh), 0.0, 100.0);
    return rec;
}

HumidityReconstruction HumidityBaseline::reconstructCorrelated(
    double tempC, double tempStdC, double tdMeanC, double tdStdC,
    double corrTTd, double pressureHpa) {
    HumidityReconstruction rec;
    rec.tempC = tempC;
    rec.dewPointC = std::min(tdMeanC, tempC);
    rec.dewPointStdC = std::max(0.0, tdStdC);

    rec.rhPct = rhFromTempDewPoint(rec.tempC, rec.dewPointC);
    rec.vpdHpa = vpdHpa(rec.tempC, rec.dewPointC);
    rec.specificHumidityKgKg = specificHumidity(rec.dewPointC, pressureHpa);
    rec.lclMeters = lclMeters(rec.tempC, rec.dewPointC);

    const double sT = std::max(0.0, tempStdC);
    const double sTd = rec.dewPointStdC;
    const double rho = std::clamp(corrTTd, 0.0, 0.95);

    const double dTdDenom = std::max(1.0, kBWaterC + rec.dewPointC);
    const double dTDenom = std::max(1.0, kBWaterC + rec.tempC);
    const double jTd = (kAWater * kBWaterC) / (dTdDenom * dTdDenom);
    const double jT = -(kAWater * kBWaterC) / (dTDenom * dTDenom);

    const double varLogRhRaw = std::max(
        0.0, jT * jT * sT * sT + jTd * jTd * sTd * sTd +
                 2.0 * rho * jT * jTd * sT * sTd);
    const double stdLogRhRaw = std::sqrt(varLogRhRaw);

    double stdLogRh = stdLogRhRaw;
    if (stdLogRhRaw > 1e-12) {
        // Near-saturation censored/truncated-normal variance reduction:
        // ln(RH/100) <= 0 imposes upper bound alpha = -mu_lnRH / sigma_lnRH.
        const double muLogRh =
            (kAWater * tdMeanC) / std::max(1.0, kBWaterC + tdMeanC) -
            (kAWater * tempC) / std::max(1.0, kBWaterC + tempC);
        const double alpha = -muLogRh / stdLogRhRaw;
        if (alpha < 6.0) {
            constexpr double kInvSqrt2Pi = 0.39894228040143267794;
            constexpr double kInvSqrt2 = 0.70710678118654752440;
            const double phi = kInvSqrt2Pi * std::exp(-0.5 * alpha * alpha);
            const double bigPhi = 0.5 * std::erfc(-alpha * kInvSqrt2);
            const double factor = std::clamp(
                alpha * alpha * bigPhi * (1.0 - bigPhi) + bigPhi - phi * phi -
                    alpha * phi * (2.0 * bigPhi - 1.0),
                0.0, 1.0);
            stdLogRh = std::sqrt(varLogRhRaw * factor);
        }
    }

    rec.rhStdPct = std::clamp(rec.rhPct * stdLogRh, 0.0, 50.0);
    rec.ci95RhLow =
        std::clamp(rec.rhPct * std::exp(-1.96 * stdLogRh), 0.0, 100.0);
    rec.ci95RhHigh =
        std::clamp(rec.rhPct * std::exp(1.96 * stdLogRh), 0.0, 100.0);
    return rec;
}

double HumidityBaseline::estimateTempTdCorrelation(
    const std::vector<KrigingSample> &tempSamps,
    const std::vector<KrigingSample> &tdSamps) {
    constexpr double kDefaultCorr = 0.65;
    constexpr size_t kMinMatchedPairs = 12;

    if (tempSamps.size() < kMinMatchedPairs ||
        tdSamps.size() < kMinMatchedPairs) {
        return kDefaultCorr;
    }

    auto makeKey = [](const KrigingSample &s) -> std::string {
        if (!s.stationId.empty()) {
            return "id:" + s.stationId + "@" +
                   std::to_string(s.timestampSec);
        }
        const long long latQ = std::llround(s.latDeg * 1e4);
        const long long lonQ = std::llround(s.lonDeg * 1e4);
        return "ll:" + std::to_string(latQ) + "," + std::to_string(lonQ) +
               "@" + std::to_string(s.timestampSec);
    };

    std::unordered_map<std::string, double> tempByKey;
    tempByKey.reserve(tempSamps.size());
    for (const auto &ts : tempSamps) {
        if (std::isfinite(ts.value)) {
            tempByKey.emplace(makeKey(ts), ts.value);
        }
    }

    std::vector<std::pair<double, double>> pairs;
    pairs.reserve(std::min(tempSamps.size(), tdSamps.size()));
    for (const auto &ds : tdSamps) {
        if (!std::isfinite(ds.value)) {
            continue;
        }
        auto it = tempByKey.find(makeKey(ds));
        if (it != tempByKey.end()) {
            pairs.emplace_back(it->second, ds.value);
        }
    }

    if (pairs.size() < kMinMatchedPairs) {
        return kDefaultCorr;
    }

    double sumT = 0.0;
    double sumTd = 0.0;
    for (const auto &[t, td] : pairs) {
        sumT += t;
        sumTd += td;
    }
    const double n = static_cast<double>(pairs.size());
    const double meanT = sumT / n;
    const double meanTd = sumTd / n;

    double cov = 0.0;
    double varT = 0.0;
    double varTd = 0.0;
    for (const auto &[t, td] : pairs) {
        const double dt = t - meanT;
        const double dtd = td - meanTd;
        cov += dt * dtd;
        varT += dt * dt;
        varTd += dtd * dtd;
    }

    if (!(varT > 1e-12) || !(varTd > 1e-12)) {
        return kDefaultCorr;
    }
    const double rho = cov / std::sqrt(varT * varTd);
    if (!std::isfinite(rho)) {
        return kDefaultCorr;
    }
    return std::clamp(rho, 0.0, 0.90);
}

double HumidityBaseline::defaultTdNoiseStd(QualityTier qt) {
    switch (qt) {
    case QualityTier::ReferencePyranometer:
        return 0.4;
    case QualityTier::OfficialNMHS:
        return 0.6;
    case QualityTier::OfficialAviation:
        return 0.9;
    case QualityTier::CitizenIoT:
        return 2.5;
    }
    return 0.8;
}

bool HumidityBaseline::sanitizeAndConvertToTd(double tempC,
                                              std::optional<double> rhPct,
                                              std::optional<double> rawTdC,
                                              double &outTdC) {
    if (!std::isfinite(tempC) || tempC < -90.0 || tempC > 65.0) {
        return false;
    }
    if (rawTdC.has_value()) {
        const double td = *rawTdC;
        if (!std::isfinite(td) || td < -100.0 || td > tempC + 0.5) {
            return false;
        }
        outTdC = std::min(td, tempC);
        return true;
    }
    if (rhPct.has_value()) {
        const double rh = *rhPct;
        if (!std::isfinite(rh) || rh < 0.5 || rh > 100.5) {
            return false;
        }
        const double clampedRh = std::clamp(rh, 0.5, 100.0);
        outTdC = dewPointFromTempRh(tempC, clampedRh);
        return std::isfinite(outTdC);
    }
    return false;
}

size_t HumidityBaseline::filterHumidityOutliers(
    std::vector<KrigingSample> &tdResidualSamples, double minScaleC,
    double rejectZ, double huberZ, double maxRadiusKm) {
    return filterOutliersSpatialMAD(tdResidualSamples, minScaleC, rejectZ,
                                    huberZ, maxRadiusKm);
}

LocalKriging::HyperparamPriors HumidityBaseline::forHumidityTd() {
    LocalKriging::HyperparamPriors p;
    p.rangeMeanKm = 180.0;
    p.rangeLogStd = 1.0;
    p.minRangeKm = 20.0;
    p.maxRangeKm = 1500.0;

    p.nuggetMean = 0.6;
    p.nuggetLogStd = 1.0;
    p.minNugget = 0.05;
    p.maxNugget = 4.0;

    p.sillLogStd = 0.8;
    p.maxSill = 30.0;

    p.timeRangeMeanHours = 8.0;
    p.timeRangeLogStd = 1.0;
    p.minTimeRangeHours = 1.0;
    p.maxTimeRangeHours = 48.0;
    return p;
}

ElevationPrior HumidityBaseline::elevationPrior(bool useCoarseGlobal) {
    ElevationPrior ep{};
    if (useCoarseGlobal) {
        ep.enabled = true;
        ep.priorSlopePerKm = kDefaultDewPointLapsePerKm;
        ep.priorStdPerKm = 2.5;
        ep.useLatitudeBaseline = false;
    } else {
        ep.enabled = false;
        ep.priorSlopePerKm = 0.0;
        ep.priorStdPerKm = 0.0;
        ep.useLatitudeBaseline = false;
    }
    return ep;
}

bool HumidityBaseline::ensureMonthOpen(int idx) const {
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

bool HumidityBaseline::sampleMonthRhPct(int monthIndex0to11, double latDeg,
                                        double lonDeg, bool coarseOnly,
                                        double &outRhPct) const {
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
    const double rhPct = raw * 0.01;
    if (!std::isfinite(rhPct) || rhPct < 0.0 || rhPct > 105.0) {
        return false;
    }
    outRhPct = std::clamp(rhPct, 0.5, 100.0);
    return true;
}

double HumidityBaseline::sampleRhInternal(double latDeg, double lonDeg,
                                          int dayOfYear,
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

    double rh0 = 0.0;
    double rh1 = 0.0;
    const bool ok0 = sampleMonthRhPct(m0, latDeg, lonDeg, coarseOnly, rh0);
    const bool ok1 = sampleMonthRhPct(m1, latDeg, lonDeg, coarseOnly, rh1);

    if (ok0 && ok1) {
        return (1.0 - w) * rh0 + w * rh1;
    }
    if (ok0) {
        return rh0;
    }
    if (ok1) {
        return rh1;
    }
    return fallbackRhPct(latDeg);
}

double HumidityBaseline::sampleRhPct(double latDeg, double lonDeg,
                                     int dayOfYear) const {
    return sampleRhInternal(latDeg, lonDeg, dayOfYear, false);
}

double HumidityBaseline::sampleRhPctCoarse(double latDeg, double lonDeg,
                                           int dayOfYear) const {
    return sampleRhInternal(latDeg, lonDeg, dayOfYear, true);
}

double HumidityBaseline::sampleDewPointC(double latDeg, double lonDeg,
                                         int dayOfYear, double elevM,
                                         double refElevM) const {
    // Use daily-mean CHELSA tas (no diurnal swing) + CHELSA hurs.
    const double tClim =
        chelsaTemp_ ? chelsaTemp_->sample(latDeg, lonDeg, dayOfYear, elevM)
                    : ChelsaBaseline::fallbackTempC(latDeg, elevM);
    const double rhClim = sampleRhPct(latDeg, lonDeg, dayOfYear);
    double td = dewPointFromTempRh(tClim, rhClim);
    if (chelsaTemp_ && std::isfinite(refElevM) &&
        std::abs(elevM - refElevM) > 1e-3) {
        td += subgridDewPointLapseC(elevM, refElevM);
    }
    return td;
}

double HumidityBaseline::sampleDewPointCCoarse(double latDeg, double lonDeg,
                                               int dayOfYear, double elevM,
                                               double refElevM) const {
    const double tClim =
        chelsaTemp_
            ? chelsaTemp_->sampleCoarse(latDeg, lonDeg, dayOfYear, elevM)
            : ChelsaBaseline::fallbackTempC(latDeg, elevM);
    const double rhClim = sampleRhPctCoarse(latDeg, lonDeg, dayOfYear);
    double td = dewPointFromTempRh(tClim, rhClim);
    if (chelsaTemp_ && std::isfinite(refElevM) &&
        std::abs(elevM - refElevM) > 1e-3) {
        td += subgridDewPointLapseC(elevM, refElevM);
    }
    return td;
}

double HumidityBaseline::sampleDewPointCAtTimestamp(double latDeg,
                                                    double lonDeg,
                                                    int64_t timestampSec,
                                                    double elevM,
                                                    double refElevM) const {
    return sampleDewPointC(latDeg, lonDeg,
                           ChelsaBaseline::dayOfYearFromTimestamp(timestampSec),
                           elevM, refElevM);
}

double HumidityBaseline::sampleDewPointCCoarseAtTimestamp(
    double latDeg, double lonDeg, int64_t timestampSec, double elevM,
    double refElevM) const {
    return sampleDewPointCCoarse(
        latDeg, lonDeg, ChelsaBaseline::dayOfYearFromTimestamp(timestampSec),
        elevM, refElevM);
}
