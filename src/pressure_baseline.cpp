#include "pressure_baseline.hpp"

#include <algorithm>
#include <cmath>
#include <ctime>
#include <numbers>

namespace {

constexpr double kPi = std::numbers::pi_v<double>;
constexpr double kTwoPi = 2.0 * kPi;
constexpr double kDegToRad = kPi / 180.0;
constexpr double kZ95 = 1.95996398454005423552;

// Dry air & standard atmosphere physical constants (WMO / ICAO)
constexpr double kRd = 287.058;                 // J / (kg * K)
constexpr double kEpsilon = 0.62198;            // R_d / R_v
constexpr double kVirtCoeff = 0.607717;         // (1 - eps) / eps
constexpr double kG0 = 9.80665;                 // m / s^2
constexpr double kLapseKPerM = 0.0065;          // K / m
constexpr double kIsaT0 = 288.15;               // K
constexpr double kIsaK = kLapseKPerM / kIsaT0;  // 2.25577e-5 m^-1
constexpr double kIsaExp = kG0 / (kRd * kLapseKPerM); // 5.255876
constexpr double kInvIsaExp = 1.0 / kIsaExp;

constexpr double kMinElevM = -500.0;
constexpr double kMaxElevM = 9000.0;
constexpr double kMinReductionTempK = 255.0; // Plateau cold-bias guard
constexpr double kMaxReductionTempK = 308.0;

// Shared hypsometric exponent E = g(phi) * z / (R_d * T_v_bar).
// Uses stdStationPressureHpa(z) inside the small humidity term so that
// stationToMslp() and mslpToStation() are exact mathematical inverses.
double hypsometricExponent(double elevM, double tempC, double latDeg,
                           double rhPct) {
    const double z = std::clamp(elevM, kMinElevM, kMaxElevM);
    const double g = PressureBaseline::gravityMs2(latDeg);
    const double pRef = PressureBaseline::stdStationPressureHpa(z);
    const double tvSurf = PressureBaseline::virtualTempK(tempC, rhPct, pRef);
    const double tvClamped =
        std::clamp(tvSurf, kMinReductionTempK, kMaxReductionTempK);
    const double tvMean = std::max(200.0, tvClamped + 0.5 * kLapseKPerM * z);
    return (g * z) / (kRd * tvMean);
}

} // namespace

double PressureBaseline::gravityMs2(double latDeg) {
    const double lat = std::clamp(latDeg, -90.0, 90.0);
    const double c2 = std::cos(2.0 * lat * kDegToRad);
    return 9.80616 * (1.0 - 0.0026373 * c2 + 5.9e-6 * c2 * c2);
}

double PressureBaseline::stdStationPressureHpa(double elevM) {
    const double z = std::clamp(elevM, kMinElevM, kMaxElevM);
    const double base = std::max(0.1, 1.0 - kIsaK * z);
    return kStandardSeaLevelHpa * std::pow(base, kIsaExp);
}

double PressureBaseline::saturationVaporPressureHpa(double tempC) {
    const double t = std::clamp(tempC, -80.0, 60.0);
    if (t >= 0.0) {
        return 6.1094 * std::exp((17.625 * t) / (t + 243.04));
    }
    return 6.1121 * std::exp((22.587 * t) / (t + 273.86));
}

double PressureBaseline::virtualTempK(double tempC, double rhPct,
                                      double pressureHpa) {
    const double tC = std::isfinite(tempC) ? std::clamp(tempC, -90.0, 65.0) : 15.0;
    const double tK = tC + 273.15;
    if (!std::isfinite(rhPct)) {
        return tK;
    }
    const double rh = std::clamp(rhPct, 0.0, 100.0) * 0.01;
    const double p = std::isfinite(pressureHpa)
                         ? std::clamp(pressureHpa, 200.0, 1200.0)
                         : kStandardSeaLevelHpa;
    const double es = saturationVaporPressureHpa(tC);
    const double e = std::min(rh * es, 0.5 * p);
    const double q = (kEpsilon * e) / std::max(1.0, p - (1.0 - kEpsilon) * e);
    return tK * (1.0 + kVirtCoeff * q);
}

double PressureBaseline::stationToMslp(double stationHpa, double elevM,
                                       double tempC, double latDeg,
                                       double rhPct) {
    if (!std::isfinite(stationHpa)) {
        return kStandardSeaLevelHpa;
    }
    const double expVal = hypsometricExponent(elevM, tempC, latDeg, rhPct);
    return stationHpa * std::exp(expVal);
}

double PressureBaseline::mslpToStation(double mslpHpa, double elevM,
                                       double tempC, double latDeg,
                                       double rhPct) {
    if (!std::isfinite(mslpHpa)) {
        return stdStationPressureHpa(elevM);
    }
    const double expVal = hypsometricExponent(elevM, tempC, latDeg, rhPct);
    return mslpHpa * std::exp(-expVal);
}

double PressureBaseline::qnhToStation(double qnhHpa, double elevM) {
    if (!std::isfinite(qnhHpa) || qnhHpa <= 0.0) {
        return stdStationPressureHpa(elevM);
    }
    const double z = std::clamp(elevM, kMinElevM, kMaxElevM);
    const double term =
        std::pow(qnhHpa / kStandardSeaLevelHpa, kInvIsaExp) - kIsaK * z;
    if (term <= 0.1) {
        return stdStationPressureHpa(z);
    }
    return kStandardSeaLevelHpa * std::pow(term, kIsaExp);
}

double PressureBaseline::qnhToMslp(double qnhHpa, double elevM, double tempC,
                                   double latDeg, double rhPct) {
    const double pStn = qnhToStation(qnhHpa, elevM);
    return stationToMslp(pStn, elevM, tempC, latDeg, rhPct);
}

PressureRef PressureBaseline::inferPressureRef(
    double rawHpa, double elevM, PressureRef hint,
    bool allowOverrideIfGrosslyInconsistent) {
    if (!std::isfinite(rawHpa)) {
        return PressureRef::Unknown;
    }

    const double z = std::isfinite(elevM) ? elevM : 0.0;
    const double pStd = stdStationPressureHpa(z);
    const double dMsl = std::abs(rawHpa - kStandardSeaLevelHpa);
    const double dStn = std::abs(rawHpa - pStd);

    if (hint == PressureRef::Unknown) {
        // Below 150 m, MSLP and station pressure differ by <= 18 hPa, so
        // assume MSLP if within plausible sea-level range.
        if (z <= 150.0) {
            return (rawHpa >= kMinMslpHpa && rawHpa <= kMaxMslpHpa)
                       ? PressureRef::Mslp
                       : PressureRef::Unknown;
        }
        if (dStn < dMsl && dStn <= 65.0 && rawHpa >= kMinStationHpa &&
            rawHpa <= kMaxStationHpa) {
            return PressureRef::Station;
        }
        if (dMsl <= 75.0 && rawHpa >= kMinMslpHpa && rawHpa <= kMaxMslpHpa) {
            return PressureRef::Mslp;
        }
        return PressureRef::Unknown;
    }

    // Optional override for misconfigured CitizenIoT stations at altitude
    // (e.g. CWOP user sending raw BMP280 pressure in an APRS QNH field).
    if (allowOverrideIfGrosslyInconsistent && z > 400.0) {
        if ((hint == PressureRef::Mslp || hint == PressureRef::AltimeterQnh) &&
            dStn < 40.0 && dMsl > 55.0) {
            return PressureRef::Station;
        }
        if (hint == PressureRef::Station && dMsl < 40.0 && dStn > 55.0) {
            return PressureRef::Mslp;
        }
    }
    return hint;
}

bool PressureBaseline::normalizeToMslp(double rawHpa, PressureRef ref,
                                       double elevM, double tempC,
                                       double latDeg, double &outMslpHpa,
                                       double rhPct,
                                       bool allowOverrideIfGrosslyInconsistent) {
    if (!std::isfinite(rawHpa) || !std::isfinite(elevM)) {
        return false;
    }
    const PressureRef resolved =
        inferPressureRef(rawHpa, elevM, ref, allowOverrideIfGrosslyInconsistent);
    if (resolved == PressureRef::Unknown) {
        return false;
    }

    double mslp = 0.0;
    switch (resolved) {
    case PressureRef::Mslp:
        if (rawHpa < kMinMslpHpa || rawHpa > kMaxMslpHpa) {
            return false;
        }
        mslp = rawHpa;
        break;
    case PressureRef::Station:
        if (rawHpa < kMinStationHpa || rawHpa > kMaxStationHpa) {
            return false;
        }
        mslp = stationToMslp(rawHpa, elevM, tempC, latDeg, rhPct);
        break;
    case PressureRef::AltimeterQnh:
        if (rawHpa < kMinMslpHpa || rawHpa > kMaxMslpHpa) {
            return false;
        }
        mslp = qnhToMslp(rawHpa, elevM, tempC, latDeg, rhPct);
        break;
    case PressureRef::Unknown:
        return false;
    }

    if (!std::isfinite(mslp) || mslp < kMinMslpHpa || mslp > kMaxMslpHpa) {
        return false;
    }
    outMslpHpa = mslp;
    return true;
}

int PressureBaseline::dayOfYearFromTimestamp(int64_t timestampSec) {
    const std::time_t tt = static_cast<std::time_t>(timestampSec);
    std::tm utc{};
    gmtime_r(&tt, &utc);
    return std::clamp(utc.tm_yday + 1, 1, 366);
}

double PressureBaseline::climatologyMslpHpa(double latDeg, int dayOfYear) {
    const double lat = std::clamp(latDeg, -90.0, 90.0);
    const int doy = std::clamp(dayOfYear, 1, 366);
    // +1 in Jan (NH winter), -1 in Jul (SH winter)
    const double season =
        std::cos(kTwoPi * (static_cast<double>(doy) - 15.0) / 365.25);

    auto gauss = [](double x, double mu, double sigma) {
        const double d = (x - mu) / sigma;
        return std::exp(-0.5 * d * d);
    };

    const double itczLat = -4.0 * season;
    const double nhSubtropLat = 31.0 - 3.0 * season;
    const double shSubtropLat = -30.0 - 3.0 * season;

    double p = kStandardSeaLevelHpa;
    p -= 3.0 * gauss(lat, itczLat, 12.0);               // Equatorial trough
    p += (5.5 + 1.0 * season) * gauss(lat, nhSubtropLat, 11.0); // NH ridge
    p += (5.5 - 1.0 * season) * gauss(lat, shSubtropLat, 11.0); // SH ridge
    p -= 7.0 * gauss(lat, 62.0, 10.0);                  // NH subpolar low
    p -= 25.0 * gauss(lat, -64.0, 11.0);                // Southern Ocean low
    return std::clamp(p, 975.0, 1030.0);
}

double PressureBaseline::atmosphericTideHpa(double latDeg, double lonDeg,
                                            int64_t timestampSec) {
    const double lat = std::clamp(latDeg, -90.0, 90.0);
    const double cosLat = std::max(0.0, std::cos(lat * kDegToRad));

    const int64_t secOfDay = ((timestampSec % 86400) + 86400) % 86400;
    const double utcHours = static_cast<double>(secOfDay) / 3600.0;
    double lstHours = std::fmod(utcHours + lonDeg / 15.0, 24.0);
    if (lstHours < 0.0) {
        lstHours += 24.0;
    }

    // Haurwitz (1956) / Dai & Wang (1999) migrating solar tides:
    //   S2: semidiurnal peak at ~09:42 & 21:42 LST, amplitude ~1.25 cos^3(lat)
    //   S1: diurnal peak at ~07:30 LST, amplitude ~0.45 cos^2(lat)
    const double cos2 = cosLat * cosLat;
    const double cos3 = cos2 * cosLat;
    const double s2 =
        1.25 * cos3 * std::cos((kTwoPi / 12.0) * (lstHours - 9.7));
    const double s1 =
        0.45 * cos2 * std::cos((kTwoPi / 24.0) * (lstHours - 7.5));
    return s2 + s1;
}

double PressureBaseline::baselineMslpHpa(double latDeg, double lonDeg,
                                         int64_t timestampSec) {
    const int doy = dayOfYearFromTimestamp(timestampSec);
    return climatologyMslpHpa(latDeg, doy) +
           atmosphericTideHpa(latDeg, lonDeg, timestampSec);
}

double PressureBaseline::toMslpResidual(double mslpHpa, double latDeg,
                                        double lonDeg, int64_t timestampSec,
                                        double l1NwpMslpHpa, double l1Rho) {
    double base = baselineMslpHpa(latDeg, lonDeg, timestampSec);
    if (std::isfinite(l1NwpMslpHpa) && l1Rho > 0.0) {
        const double rho = std::clamp(l1Rho, 0.0, 1.0);
        base += rho * (l1NwpMslpHpa - base);
    }
    return mslpHpa - base;
}

PressureReconstruction PressureBaseline::reconstruct(
    double residualMeanHpa, double residualStdHpa, double latDeg, double lonDeg,
    double elevM, int64_t timestampSec, double tempC, double rhPct,
    double l1NwpMslpHpa, double l1Rho) {
    double base = baselineMslpHpa(latDeg, lonDeg, timestampSec);
    if (std::isfinite(l1NwpMslpHpa) && l1Rho > 0.0) {
        const double rho = std::clamp(l1Rho, 0.0, 1.0);
        base += rho * (l1NwpMslpHpa - base);
    }

    const double meanRes = std::isfinite(residualMeanHpa) ? residualMeanHpa : 0.0;
    const double stdMslp =
        std::isfinite(residualStdHpa) ? std::max(0.0, residualStdHpa) : 0.0;

    const double mslp = std::clamp(base + meanRes, kMinMslpHpa, kMaxMslpHpa);
    const double pStn = mslpToStation(mslp, elevM, tempC, latDeg, rhPct);
    const double scale = (mslp > 1.0) ? (pStn / mslp) : 1.0;
    const double stdStn = stdMslp * scale;

    PressureReconstruction out;
    out.mslpHpa = mslp;
    out.mslpStdHpa = stdMslp;
    out.mslpCi95Low = std::max(kMinMslpHpa, mslp - kZ95 * stdMslp);
    out.mslpCi95High = std::min(kMaxMslpHpa, mslp + kZ95 * stdMslp);

    out.stationHpa = pStn;
    out.stationStdHpa = stdStn;
    out.stationCi95Low = std::max(200.0, pStn - kZ95 * stdStn);
    out.stationCi95High = std::min(kMaxStationHpa, pStn + kZ95 * stdStn);

    out.airDensityKgM3 = moistAirDensityKgM3(pStn, tempC, rhPct);
    out.airMassPressureFactor = airMassPressureFactor(pStn);
    return out;
}

double PressureBaseline::moistAirDensityKgM3(double stationHpa, double tempC,
                                             double rhPct) {
    const double pPa = std::max(10000.0, stationHpa * 100.0);
    const double tvK = virtualTempK(tempC, rhPct, stationHpa);
    return pPa / (kRd * tvK);
}

double PressureBaseline::airMassPressureFactor(double stationHpa) {
    if (!std::isfinite(stationHpa)) {
        return 1.0;
    }
    return std::clamp(stationHpa / kStandardSeaLevelHpa, 0.30, 1.15);
}

LocalKriging::HyperparamPriors PressureBaseline::krigingPriors() {
    LocalKriging::HyperparamPriors p;
    p.rangeMeanKm = 650.0;
    p.rangeLogStd = 0.7;
    p.minRangeKm = 150.0;
    p.maxRangeKm = 2000.0;

    p.nuggetMean = 0.25;
    p.nuggetLogStd = 0.8;
    p.minNugget = 0.04;
    p.maxNugget = 4.0;

    p.sillLogStd = 0.8;
    p.maxSill = 250.0;

    p.timeRangeMeanHours = 12.0;
    p.timeRangeLogStd = 0.8;
    p.minTimeRangeHours = 2.0;
    p.maxTimeRangeHours = 72.0;
    return p;
}

ElevationPrior PressureBaseline::elevationPrior() {
    ElevationPrior ep{};
    ep.enabled = false;
    ep.priorSlopePerKm = 0.0;
    ep.priorStdPerKm = 0.0;
    ep.useLatitudeBaseline = false;
    return ep;
}

double PressureBaseline::tierNoiseStdHpa(uint8_t qualityTier) {
    switch (qualityTier) {
    case 3: // ReferencePyranometer / Reference
    case 2: // OfficialNMHS
        return 0.3;
    case 1: // OfficialAviation (METAR QNH)
        return 0.5;
    case 0: // CitizenIoT (BMP280 / CWOP)
    default:
        return 2.5;
    }
}

double PressureBaseline::stationElevNoiseVarHpa2(double elevUncertaintyM) {
    if (!std::isfinite(elevUncertaintyM) || elevUncertaintyM <= 0.0) {
        return 0.0;
    }
    // Near sea level dP/dz ~ -0.12 hPa/m
    const double dp = 0.12 * elevUncertaintyM;
    return dp * dp;
}

std::vector<KrigingSample> PressureBaseline::prepareKrigingSamples(
    const std::vector<PressureObsInput> &obs, int64_t fallbackTimestamp,
    size_t *outRejectedCount) {
    size_t rejected = 0;
    struct PreSample {
        KrigingSample ks;
        uint8_t qTier{2};
    };
    struct OfficialRef {
        double latDeg{0.0};
        double lonDeg{0.0};
        double residual{0.0};
    };

    std::vector<PreSample> pre;
    pre.reserve(obs.size());
    std::vector<OfficialRef> officialRefs;

    for (const auto &in : obs) {
        if (!std::isfinite(in.latDeg) || !std::isfinite(in.lonDeg) ||
            in.latDeg < -90.0 || in.latDeg > 90.0) {
            ++rejected;
            continue;
        }
        const bool isCitizen = (in.qualityTier == 0);
        double mslp = 0.0;
        if (!normalizeToMslp(in.rawPressureHpa, in.ref, in.elevationM, in.tempC,
                             in.latDeg, mslp, in.rhPct, isCitizen)) {
            ++rejected;
            continue;
        }
        const int64_t ts =
            (in.timestampSec > 0) ? in.timestampSec : fallbackTimestamp;
        const double residual = toMslpResidual(mslp, in.latDeg, in.lonDeg, ts);

        double nVar = in.noiseVar;
        if (!std::isfinite(nVar) || nVar <= 0.0) {
            const double s = tierNoiseStdHpa(in.qualityTier);
            nVar = s * s;
        }
        if (in.ref == PressureRef::Station || in.ref == PressureRef::Unknown) {
            nVar += stationElevNoiseVarHpa2(in.elevUncertaintyM);
        }
        nVar = std::clamp(nVar, 0.04, 100.0);

        KrigingSample ks;
        ks.latDeg = in.latDeg;
        ks.lonDeg = in.lonDeg;
        ks.elevationM = in.elevationM;
        ks.value = residual;
        ks.timestampSec = ts;
        ks.stationId = in.stationId;
        ks.noiseVar = nVar;

        if (in.qualityTier >= 1) {
            officialRefs.push_back({in.latDeg, in.lonDeg, residual});
        }
        pre.push_back({std::move(ks), in.qualityTier});
    }

    // CitizenIoT cross-check vs nearby official stations (80 km, 6.0 hPa)
    std::vector<KrigingSample> samples;
    samples.reserve(pre.size());
    for (auto &ps : pre) {
        if (ps.qTier == 0 && !officialRefs.empty()) {
            std::vector<double> nearVals;
            const double cosLat =
                std::max(0.15, std::cos(ps.ks.latDeg * kDegToRad));
            for (const auto &ref : officialRefs) {
                const double dLatKm = (ref.latDeg - ps.ks.latDeg) * 111.32;
                if (std::abs(dLatKm) > 80.0) continue;
                const double dLonKm =
                    std::remainder(ref.lonDeg - ps.ks.lonDeg, 360.0) * 111.32 *
                    cosLat;
                if (dLatKm * dLatKm + dLonKm * dLonKm <= 80.0 * 80.0) {
                    nearVals.push_back(ref.residual);
                }
            }
            if (!nearVals.empty()) {
                std::sort(nearVals.begin(), nearVals.end());
                const double med = nearVals[nearVals.size() / 2];
                if (std::abs(ps.ks.value - med) > 6.0) {
                    ++rejected;
                    continue;
                }
            }
        }
        samples.push_back(std::move(ps.ks));
    }

    // Universal Spatial-MAD + Huber QC in MSLP residual space
    rejected += filterOutliersSpatialMAD(samples, 2.0, 5.0, 3.0, 250.0);

    if (outRejectedCount) {
        *outRejectedCount = rejected;
    }
    return samples;
}
