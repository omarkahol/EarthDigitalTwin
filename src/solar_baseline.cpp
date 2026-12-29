#include "solar_baseline.hpp"
#include "solar.hpp"

#include <glm/geometric.hpp>

#include <algorithm>
#include <cmath>
#include <ctime>

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kTwoPi = 2.0 * kPi;
constexpr double kDegToRad = kPi / 180.0;
constexpr double kRadToDeg = 180.0 / kPi;
constexpr double kEarthRadiusM = 6371000.0;
constexpr double kZ95 = 1.95996398454005423552;

int dayOfYearUtc(int64_t timestampSec) {
    const std::time_t tt = static_cast<std::time_t>(timestampSec);
    std::tm utc{};
    gmtime_r(&tt, &utc);
    return std::clamp(utc.tm_yday + 1, 1, 366);
}

} // namespace

double HorizonProfile::horizonAngleAt(double azRad) const {
    double a = std::fmod(azRad, kTwoPi);
    if (a < 0.0) {
        a += kTwoPi;
    }
    const double sectorF = a * (static_cast<double>(kNumSectors) / kTwoPi);
    const int s0 = static_cast<int>(std::floor(sectorF)) % kNumSectors;
    const int s1 = (s0 + 1) % kNumSectors;
    const double frac = sectorF - std::floor(sectorF);
    return (1.0 - frac) * horizonElevRad[static_cast<size_t>(s0)] +
           frac * horizonElevRad[static_cast<size_t>(s1)];
}

SolarAngles computeSolarAngles(double latDeg, double lonDeg,
                               int64_t timestampSec) {
    const SolarPosition pos = computeSolarPositionUTC(timestampSec);
    const double declRad = pos.subsolarLatDeg * kDegToRad;
    const double phi = latDeg * kDegToRad;
    const double hourAngle = (lonDeg - pos.subsolarLonDeg) * kDegToRad;

    const double sinPhi = std::sin(phi);
    const double cosPhi = std::cos(phi);
    const double sinDec = std::sin(declRad);
    const double cosDec = std::cos(declRad);
    const double sinH = std::sin(hourAngle);
    const double cosH = std::cos(hourAngle);

    // Local East-North-Up (ENU) unit sun vector
    const double sunE = -cosDec * sinH;
    const double sunN = cosPhi * sinDec - sinPhi * cosDec * cosH;
    const double sunU = std::clamp(sinPhi * sinDec + cosPhi * cosDec * cosH,
                                   -1.0, 1.0);

    double az = std::atan2(sunE, sunN);
    if (az < 0.0) {
        az += kTwoPi;
    }

    SolarAngles out;
    out.azRad = az;
    out.elevRad = std::asin(sunU);
    out.sunEnu = glm::dvec3(sunE, sunN, sunU);
    return out;
}

HorizonProfile computeHorizonProfile(double latDeg, double lonDeg,
                                     ElevationService &elev) {
    HorizonProfile hp;
    constexpr uint8_t kFineDemZoom = 14;
    const double z0 = elev.sampleDetailed(latDeg, lonDeg, kFineDemZoom);

    const double latRad = latDeg * kDegToRad;
    const double cosLat = std::max(0.05, std::cos(latRad));
    const double degPerMeterLat = kRadToDeg / kEarthRadiusM;
    const double degPerMeterLon = kRadToDeg / (kEarthRadiusM * cosLat);

    // Local DEM slope/aspect unit normal via central differences (10 m spacing)
    constexpr double kGradStepM = 10.0;
    const double zE = elev.sampleDetailed(
        latDeg, lonDeg + kGradStepM * degPerMeterLon, kFineDemZoom);
    const double zW = elev.sampleDetailed(
        latDeg, lonDeg - kGradStepM * degPerMeterLon, kFineDemZoom);
    const double zN = elev.sampleDetailed(
        latDeg + kGradStepM * degPerMeterLat, lonDeg, kFineDemZoom);
    const double zS = elev.sampleDetailed(
        latDeg - kGradStepM * degPerMeterLat, lonDeg, kFineDemZoom);

    const double dzdE = (zE - zW) / (2.0 * kGradStepM);
    const double dzdN = (zN - zS) / (2.0 * kGradStepM);
    hp.normal = glm::normalize(glm::dvec3(-dzdE, -dzdN, 1.0));
    hp.slopeRad = std::acos(std::clamp(hp.normal.z, -1.0, 1.0));

    // 36-sector 360-degree multi-scale horizon march: 48 geometrically-spaced
    // steps from 10 m out to 25,000 m (z=14 <= 1 km, z=12 <= 5 km, z=10 > 5 km),
    // correcting for Earth curvature.
    constexpr int kNumSteps = 48;
    constexpr double kMinDistM = 10.0;
    constexpr double kMaxDistM = 25000.0;
    const double logMin = std::log(kMinDistM);
    const double logMax = std::log(kMaxDistM);

    double svfSum = 0.0;
    for (int s = 0; s < HorizonProfile::kNumSectors; ++s) {
        const double az =
            static_cast<double>(s) * (kTwoPi / HorizonProfile::kNumSectors);
        const double dirE = std::sin(az);
        const double dirN = std::cos(az);

        double maxElevRad = 0.0;
        for (int step = 0; step < kNumSteps; ++step) {
            const double t =
                static_cast<double>(step) / static_cast<double>(kNumSteps - 1);
            const double distM = std::exp(logMin + t * (logMax - logMin));
            const uint8_t stepZoom =
                (distM <= 1000.0) ? 14 : ((distM <= 5000.0) ? 12 : 10);
            const double sLat =
                std::clamp(latDeg + dirN * distM * degPerMeterLat, -85.0, 85.0);
            const double sLon = lonDeg + dirE * distM * degPerMeterLon;
            const double zSample = elev.sampleDetailed(sLat, sLon, stepZoom);

            // Earth curvature drop = d^2 / (2 * R)
            const double curvDrop = (distM * distM) / (2.0 * kEarthRadiusM);
            const double dz = (zSample - z0) - curvDrop;
            const double angle = std::atan2(dz, distM);
            if (angle > maxElevRad) {
                maxElevRad = angle;
            }
        }

        hp.horizonElevRad[static_cast<size_t>(s)] = maxElevRad;
        const double c = std::cos(maxElevRad);
        svfSum += c * c;
    }

    hp.svf =
        std::clamp(svfSum / static_cast<double>(HorizonProfile::kNumSectors),
                   0.0, 1.0);
    return hp;
}

namespace {

struct ClearSkyHoriz {
    SolarAngles sa;
    double appElevRad{0.0};
    double sinElev{0.0};
    double i0{0.0};
    double toaHoriz{0.0};
    double ghiClear{0.0};
    double directHorizClear{0.0};
    double diffuseHorizClear{0.0};
    bool isNight{true};
};

ClearSkyHoriz evaluateIneichenPerezHoriz(double latDeg, double lonDeg,
                                          double elevM, int64_t timestampSec) {
    ClearSkyHoriz out;
    out.sa = computeSolarAngles(latDeg, lonDeg, timestampSec);
    const double elevDeg = out.sa.elevRad * kRadToDeg;
    if (elevDeg <= -0.85) {
        return out;
    }

    // Bennett/Saemundsson atmospheric refraction
    const double refrArg = (elevDeg + 10.3 / (elevDeg + 5.11)) * kDegToRad;
    const double refrDeg = 1.02 / (60.0 * std::tan(refrArg));
    const double appElevDeg = elevDeg + std::max(0.0, refrDeg);
    if (appElevDeg <= 0.0) {
        return out;
    }

    out.isNight = false;
    out.appElevRad = appElevDeg * kDegToRad;
    out.sinElev = std::sin(out.appElevRad);
    const double zenithDeg = 90.0 - appElevDeg;

    // Kasten-Young (1989) relative air mass (Ineichen-Perez fh1/fh2 already
    // encode altitude pressure scaling, so do not multiply amRel by exp(-h/8434.5)).
    const double h = std::max(0.0, elevM);
    const double amRel =
        1.0 / (out.sinElev +
               0.50572 * std::pow(std::max(0.1, 96.07995 - zenithDeg), -1.6364));
    const double am = std::clamp(amRel, 0.5, 38.0);

    const int doy = dayOfYearUtc(timestampSec);
    const double tl = estimateLinkeTurbidity(latDeg, elevM, doy, lonDeg);

    // Eccentricity correction factor for Earth-Sun distance
    const double ecc = 1.0 + 0.033 * std::cos(kTwoPi * doy / 365.0);
    out.i0 = 1361.0 * ecc;
    out.toaHoriz = out.i0 * out.sinElev;

    // Ineichen-Perez (2002) clear-sky horizontal GHI & DNI
    const double fh1 = std::exp(-h / 8000.0);
    const double fh2 = std::exp(-h / 1250.0);
    const double cg1 = 5.09e-5 * h + 0.868;
    const double cg2 = 3.92e-5 * h + 0.0387;

    const double ghiRaw =
        cg1 * out.i0 * out.sinElev *
        std::exp(-cg2 * am * (fh1 + fh2 * (tl - 1.0)));
    out.ghiClear = std::clamp(ghiRaw, 0.0, out.toaHoriz * 0.96);

    const double b = 0.664 + 0.163 / std::max(0.1, fh1);
    const double dniClear = std::clamp(
        b * out.i0 * std::exp(-0.09 * am * (tl - 1.0)), 0.0,
        out.ghiClear / std::max(0.03, out.sinElev));

    out.directHorizClear =
        std::clamp(dniClear * out.sinElev, 0.0, out.ghiClear);
    out.diffuseHorizClear = std::max(0.0, out.ghiClear - out.directHorizClear);
    return out;
}

ClearSkyResult transposeToTerrain(double directHoriz, double diffuseHoriz,
                                  const ClearSkyHoriz &cs,
                                  const HorizonProfile &hp,
                                  bool terrainTiltedPOA, double albedo) {
    ClearSkyResult res;
    const double horizonAngle = hp.horizonAngleAt(cs.sa.azRad);
    constexpr double kSunRadiusRad = 0.266 * kDegToRad;
    const double penumbraT = std::clamp(
        (cs.appElevRad - (horizonAngle - kSunRadiusRad)) /
            (2.0 * kSunRadiusRad),
        0.0, 1.0);
    const double beamVis = penumbraT * penumbraT * (3.0 - 2.0 * penumbraT);
    const double dni = directHoriz / std::max(0.03, cs.sinElev);
    const double ai = std::clamp(dni / std::max(1.0, cs.i0), 0.0, 1.0);

    if (!terrainTiltedPOA) {
        res.inShadow = (beamVis <= 0.0);
        res.direct = directHoriz * beamVis;
        res.diffuse = diffuseHoriz * ((1.0 - ai) * hp.svf + ai * beamVis);
    } else {
        const double cosInc =
            std::max(0.0, glm::dot(hp.normal, cs.sa.sunEnu));
        const double vis = (cosInc <= 0.0) ? 0.0 : beamVis;
        res.inShadow = (vis <= 0.0);
        res.direct = dni * cosInc * vis;

        // Perez (1990) all-weather diffuse transposition
        const double zenithRad = kPi * 0.5 - cs.appElevRad;
        const double zenithDeg = zenithRad * kRadToDeg;
        const double amRel =
            1.0 / (std::max(0.065, cs.sinElev) +
                   0.50572 *
                       std::pow(std::max(0.1, 96.07995 - zenithDeg), -1.6364));
        const double delta = diffuseHoriz * amRel / std::max(1.0, cs.i0);
        constexpr double kKappa = 1.041;
        const double z3 = kKappa * zenithRad * zenithRad * zenithRad;
        const double eps =
            ((diffuseHoriz + dni) / std::max(1.0, diffuseHoriz) + z3) /
            (1.0 + z3);

        struct PerezBin {
            double epsMax;
            double f11, f12, f13, f21, f22, f23;
        };
        static constexpr PerezBin kPerezTable[8] = {
            {1.065, -0.008, 0.588, -0.062, -0.060, 0.072, -0.022},
            {1.230, 0.130, 0.683, -0.151, -0.019, 0.066, -0.029},
            {1.500, 0.330, 0.487, -0.221, 0.055, -0.064, -0.026},
            {1.950, 0.568, 0.187, -0.295, 0.109, -0.152, -0.014},
            {2.800, 0.873, -0.392, -0.362, 0.226, -0.462, 0.001},
            {4.500, 1.132, -1.237, -0.412, 0.288, -0.823, 0.056},
            {6.200, 1.060, -1.600, -0.359, 0.264, -1.127, 0.131},
            {1e9, 0.678, -0.327, -0.250, 0.156, -1.377, 0.251},
        };
        const PerezBin *bin = &kPerezTable[7];
        for (int b = 0; b < 8; ++b) {
            if (eps < kPerezTable[b].epsMax) {
                bin = &kPerezTable[b];
                break;
            }
        }
        const double horizFade = std::clamp(cs.sinElev / 0.0871557, 0.0, 1.0);
        const double f1 =
            std::max(0.0, bin->f11 + bin->f12 * delta + bin->f13 * zenithRad) *
            horizFade * horizFade;
        const double f2 =
            (bin->f21 + bin->f22 * delta + bin->f23 * zenithRad) * horizFade;
        const double bTerm = std::max(0.0871557, cs.sinElev); // cos(85 deg)

        // Exact Dozier & Frew (1990) tilted-plane sky view factor over horizon sectors
        double svfTiltedSum = 0.0;
        const double cosBeta = std::cos(hp.slopeRad);
        const double sinBeta = std::sin(hp.slopeRad);
        const double tanBeta = std::tan(hp.slopeRad);
        const double halfPi = 0.5 * kPi;
        for (int s = 0; s < HorizonProfile::kNumSectors; ++s) {
            const double azRad =
                (kTwoPi * static_cast<double>(s)) /
                static_cast<double>(HorizonProfile::kNumSectors);
            // In local ENU, unit horizontal ray at azimuth azRad is (sin(az), cos(az), 0).
            const double sinBetaCosAlpha =
                hp.normal.x * std::sin(azRad) + hp.normal.y * std::cos(azRad);
            const double cosAlpha =
                (sinBeta > 1e-6) ? (sinBetaCosAlpha / sinBeta) : 0.0;
            const double selfHoriz = std::atan(-tanBeta * cosAlpha);
            const double hEff = std::clamp(
                std::max({0.0, hp.horizonElevRad[static_cast<size_t>(s)],
                          selfHoriz}),
                0.0, halfPi);
            const double thetaH = halfPi - hEff;
            const double sinT = std::sin(thetaH);
            const double cosT = std::cos(thetaH);
            svfTiltedSum +=
                cosBeta * sinT * sinT +
                sinBetaCosAlpha * (thetaH - sinT * cosT);
        }
        const double svfTilted = std::clamp(
            svfTiltedSum / static_cast<double>(HorizonProfile::kNumSectors),
            0.0, 1.0);

        const double circumsolar =
            diffuseHoriz * f1 * (cosInc / bTerm) * vis;
        const double isotropic = diffuseHoriz * (1.0 - f1) * svfTilted;
        const double horizonBright =
            diffuseHoriz * f2 * std::sin(hp.slopeRad) * hp.svf;
        const double ghiHorizEff =
            directHoriz * beamVis + diffuseHoriz * hp.svf;
        const double viewGround = std::clamp(1.0 - svfTilted, 0.0, 1.0);
        const double albedoRefl = albedo * ghiHorizEff * viewGround;
        res.diffuse = circumsolar + isotropic + horizonBright + albedoRefl;
    }

    res.direct = std::max(0.0, res.direct);
    res.diffuse = std::max(0.0, res.diffuse);
    res.ghi = res.direct + res.diffuse;
    return res;
}

} // namespace

double estimateLinkeTurbidity(double latDeg, double elevM, int dayOfYear,
                              double lonDeg) {
    const double absLat = std::abs(latDeg);
    const double baseTl = 2.0 + 2.0 * std::cos(absLat * kDegToRad);
    const double peakDoy = (latDeg >= 0.0) ? 196.0 : 14.0;
    const double seasonal =
        0.45 * std::cos(kTwoPi * (dayOfYear - peakDoy) / 365.0) *
        std::min(1.0, absLat / 30.0);
    // Regional dust/arid belt (Sahara/Arabia/Central Asia) & maritime modulation
    double regional = 0.0;
    if (latDeg >= 12.0 && latDeg <= 36.0 && lonDeg >= -15.0 && lonDeg <= 65.0) {
        regional += 0.50;
    } else if (absLat > 40.0 && elevM < 300.0) {
        regional -= 0.25;
    }
    const double elevFactor = std::exp(-std::max(0.0, elevM) / 3500.0);
    return std::clamp(1.0 + (baseTl + seasonal + regional - 1.0) * elevFactor,
                      1.5, 7.0);
}

double estimateSurfaceAlbedo(double latDeg, double elevM, int dayOfYear,
                             double tempC) {
    if (!std::isfinite(tempC)) {
        const double peakColdDoy = (latDeg >= 0.0) ? 15.0 : 196.0;
        tempC = 15.0 + 20.0 * std::cos(latDeg * kDegToRad) -
                12.0 * std::sin(std::abs(latDeg) * kDegToRad) *
                    std::cos(kTwoPi * (dayOfYear - peakColdDoy) / 365.0) -
                6.5 * std::max(0.0, elevM) * 1e-3;
    }
    const double snowFrac = std::clamp((2.0 - tempC) / 6.0, 0.0, 1.0);
    return 0.20 + 0.40 * snowFrac;
}

ClearSkyResult evaluateClearSky(double latDeg, double lonDeg, double elevM,
                                int64_t timestampSec, const HorizonProfile &hp,
                                bool terrainTiltedPOA, double tempC) {
    const ClearSkyHoriz cs =
        evaluateIneichenPerezHoriz(latDeg, lonDeg, elevM, timestampSec);
    if (cs.isNight || cs.ghiClear <= 0.0) {
        ClearSkyResult night;
        night.inShadow = true;
        return night;
    }
    const int doy = dayOfYearUtc(timestampSec);
    const double albedo = estimateSurfaceAlbedo(latDeg, elevM, doy, tempC);
    return transposeToTerrain(cs.directHorizClear, cs.diffuseHorizClear, cs, hp,
                              terrainTiltedPOA, albedo);
}

double toClearnessIndex(double obsWm2, double clearWm2) {
    if (clearWm2 < 10.0) {
        return 0.0;
    }
    return std::clamp(std::max(0.0, obsWm2) / clearWm2, 0.0, 1.35);
}

ClearnessReconstruction fromClearnessIndex(double ktMean, double ktStd,
                                           double clearWm2) {
    ClearnessReconstruction out;
    if (clearWm2 <= 0.0) {
        return out; // Strictly 0 at night
    }
    const double m = std::max(0.0, ktMean);
    const double s = std::max(0.0, ktStd);
    out.mean = m * clearWm2;
    out.stdDev = s * clearWm2;
    out.ci95Low = std::max(0.0, out.mean - kZ95 * out.stdDev);
    out.ci95High = out.mean + kZ95 * out.stdDev;
    return out;
}

CloudTransmission evaluateCloudTransmission(double lowFrac, double midFrac,
                                            double highFrac, double sinElev,
                                            double albedo) {
    const double cL = std::clamp(lowFrac, 0.0, 1.0);
    const double cM = std::clamp(midFrac, 0.0, 1.0);
    const double cH = std::clamp(highFrac, 0.0, 1.0);
    const double mu0 = std::clamp(sinElev, 0.08, 1.0);
    const double alb = std::clamp(albedo, 0.0, 0.85);

    const double pathScale = std::pow(mu0, 0.18);
    const double tL = std::clamp(0.40 * pathScale + 0.06, 0.18, 0.48);
    const double tM = std::clamp(0.54 * pathScale + 0.06, 0.40, 0.75);
    const double tH = std::clamp(0.84 * pathScale + 0.04, 0.75, 0.96);

    const double TL = 1.0 - (1.0 - tL) * std::pow(cL, 1.6);
    const double TM = 1.0 - (1.0 - tM) * std::pow(cM, 1.5);
    const double TH = 1.0 - (1.0 - tH) * std::pow(cH, 1.5);
    const double TRaw = TL * TM * TH;

    const double rCloud = std::clamp(0.55 * (1.0 - TRaw), 0.0, 0.55);
    const double snowBoost = 1.0 / std::max(0.5, 1.0 - alb * rCloud);

    CloudTransmission out;
    out.ktCloud = std::clamp(TRaw * snowBoost, 0.08, 1.0);
    out.diffuseFloor = std::clamp(
        0.88 * std::pow(cL, 1.2) +
            0.65 * std::pow(cM, 1.3) * (1.0 - 0.5 * cL) +
            0.25 * cH * (1.0 - 0.5 * std::max(cL, cM)),
        0.0, 0.98);
    return out;
}

ClearnessReconstruction reconstructSolarIrradiance(
    double latDeg, double lonDeg, double elevM, int64_t timestampSec,
    double ktMean, double ktStd, const HorizonProfile &hp,
    bool terrainTiltedPOA, double tempC, double cloudDiffuseFloor) {
    ClearnessReconstruction out;
    const ClearSkyHoriz cs =
        evaluateIneichenPerezHoriz(latDeg, lonDeg, elevM, timestampSec);
    if (cs.isNight || cs.ghiClear <= 0.0) {
        return out; // Strictly 0 at night
    }

    const int doy = dayOfYearUtc(timestampSec);
    const double albedo = estimateSurfaceAlbedo(latDeg, elevM, doy, tempC);
    const double kdClear =
        cs.diffuseHorizClear / std::max(1.0, cs.ghiClear);

    auto evalAtKt = [&](double kt) -> double {
        const double ktClamped = std::clamp(kt, 0.0, 1.35);
        const double ghiHoriz = ktClamped * cs.ghiClear;
        const double KT =
            std::clamp(ghiHoriz / std::max(1.0, cs.toaHoriz), 0.0, 1.0);

        // Erbs (1982) diffuse fraction correlation
        double kdErbs = 0.165;
        if (KT <= 0.22) {
            kdErbs = 1.0 - 0.09 * KT;
        } else if (KT <= 0.80) {
            const double KT2 = KT * KT;
            const double KT3 = KT2 * KT;
            const double KT4 = KT2 * KT2;
            kdErbs = 0.9511 - 0.1604 * KT + 4.388 * KT2 - 16.638 * KT3 +
                     12.336 * KT4;
        }

        // Smoothly converge to Ineichen-Perez clear-sky kd as k_t -> 1.0
        const double kdCloud = std::max(kdErbs, kdClear);
        const double w = std::clamp((ktClamped - 0.85) / 0.15, 0.0, 1.0);
        double kd =
            std::clamp((1.0 - w) * kdCloud + w * kdClear, kdClear, 1.0);
        if (cloudDiffuseFloor > 0.0 && ktClamped < 0.90) {
            const double cw = std::clamp((0.90 - ktClamped) / 0.15, 0.0, 1.0);
            kd = std::max(kd, cw * std::clamp(cloudDiffuseFloor, 0.0, 1.0));
        }

        const double diffH = ghiHoriz * kd;
        const double dirH = ghiHoriz * (1.0 - kd);
        return transposeToTerrain(dirH, diffH, cs, hp, terrainTiltedPOA, albedo)
            .ghi;
    };

    out.mean = evalAtKt(ktMean);
    {
        const double ktClamped = std::clamp(ktMean, 0.0, 1.35);
        const double ghiH = ktClamped * cs.ghiClear;
        const double KT =
            std::clamp(ghiH / std::max(1.0, cs.toaHoriz), 0.0, 1.0);
        double kdErbs = 0.165;
        if (KT <= 0.22) {
            kdErbs = 1.0 - 0.09 * KT;
        } else if (KT <= 0.80) {
            const double KT2 = KT * KT;
            const double KT3 = KT2 * KT;
            const double KT4 = KT2 * KT2;
            kdErbs = 0.9511 - 0.1604 * KT + 4.388 * KT2 - 16.638 * KT3 +
                     12.336 * KT4;
        }
        const double kdCloud = std::max(kdErbs, kdClear);
        const double w = std::clamp((ktClamped - 0.85) / 0.15, 0.0, 1.0);
        double kd =
            std::clamp((1.0 - w) * kdCloud + w * kdClear, kdClear, 1.0);
        if (cloudDiffuseFloor > 0.0 && ktClamped < 0.90) {
            const double cw = std::clamp((0.90 - ktClamped) / 0.15, 0.0, 1.0);
            kd = std::max(kd, cw * std::clamp(cloudDiffuseFloor, 0.0, 1.0));
        }
        const double diffH = ghiH * kd;
        const double dirH = ghiH * (1.0 - kd);
        const double horizonAngle = hp.horizonAngleAt(cs.sa.azRad);
        constexpr double kSunRadiusRad = 0.266 * kDegToRad;
        const double penumbraT = std::clamp(
            (cs.appElevRad - (horizonAngle - kSunRadiusRad)) /
                (2.0 * kSunRadiusRad),
            0.0, 1.0);
        out.ghiHoriz = ghiH;
        out.dni = dirH / std::max(0.03, cs.sinElev);
        out.dhi = diffH;
        out.beamVis = penumbraT * penumbraT * (3.0 - 2.0 * penumbraT);
        out.albedo = albedo;
    }
    if (ktStd > 0.0) {
        const double hi = evalAtKt(ktMean + ktStd);
        if (ktMean >= ktStd) {
            const double lo = evalAtKt(ktMean - ktStd);
            out.stdDev = std::max(0.0, 0.5 * (hi - lo));
        } else {
            // Avoid halving stdDev when ktMean - ktStd would clamp at 0
            out.stdDev = std::max(0.0, hi - out.mean);
        }
        out.ci95Low =
            std::max(0.0, evalAtKt(std::max(0.0, ktMean - kZ95 * ktStd)));
        out.ci95High = evalAtKt(ktMean + kZ95 * ktStd);
    } else {
        out.ci95Low = out.mean;
        out.ci95High = out.mean;
    }
    return out;
}
