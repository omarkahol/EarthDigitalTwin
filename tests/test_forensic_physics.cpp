#include "humidity_baseline.hpp"
#include "kriging.hpp"
#include "precip_baseline.hpp"
#include "pressure_baseline.hpp"
#include "solar.hpp"
#include "solar_baseline.hpp"
#include "wind_baseline.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <numbers>
#include <numeric>
#include <random>
#include <vector>

#define FORENSIC_CHECK(cond)                                                   \
    do {                                                                       \
        if (!(cond)) {                                                         \
            std::cerr << "FORENSIC_CHECK FAILED at " << __FILE__ << ":"        \
                      << __LINE__ << ": " << #cond << "\n";                    \
            std::exit(1);                                                      \
        }                                                                      \
    } while (false)

namespace {

constexpr double kPi = std::numbers::pi_v<double>;

bool choleskyLower(const std::vector<double> &A, size_t n,
                   std::vector<double> &L) {
    L.assign(n * n, 0.0);
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = 0; j <= i; ++j) {
            double sum = A[i * n + j];
            for (size_t k = 0; k < j; ++k) {
                sum -= L[i * n + k] * L[j * n + k];
            }
            if (i == j) {
                if (!(sum > 0.0) || !std::isfinite(sum)) {
                    return false;
                }
                L[i * n + j] = std::sqrt(sum);
            } else {
                L[i * n + j] = sum / L[j * n + j];
            }
        }
    }
    return true;
}

// ============================================================================
// 1. Psychrometrics, Thermodynamics & Monte Carlo UQ
// ============================================================================
void testPsychrometricsAndMonteCarloUQ() {
    // 1a. Deterministic thermodynamic invariants across [-40, 45] C & [5, 100]%
    for (double T = -40.0; T <= 45.0; T += 5.0) {
        for (double rh = 5.0; rh <= 100.0; rh += 15.0) {
            const double td = HumidityBaseline::dewPointFromTempRh(T, rh);
            FORENSIC_CHECK(std::isfinite(td));
            FORENSIC_CHECK(td <= T + 1e-12);

            const double rhBack = HumidityBaseline::rhFromTempDewPoint(T, td);
            FORENSIC_CHECK(rhBack >= 0.0 && rhBack <= 100.0);
            FORENSIC_CHECK(std::abs(rhBack - rh) < 1e-7);

            const double vpd = HumidityBaseline::vpdHpa(T, td);
            FORENSIC_CHECK(vpd >= 0.0);
            const double q = HumidityBaseline::specificHumidity(td, 1013.25);
            FORENSIC_CHECK(q >= 0.0 && q < 0.1);
            const double lcl = HumidityBaseline::lclMeters(T, td);
            FORENSIC_CHECK(lcl >= 0.0);

            if (T < 0.0) {
                const double tf = HumidityBaseline::frostPointFromTempRh(T, rh);
                FORENSIC_CHECK(tf >= td - 1e-9);
            }
        }
    }

    // 1b. Supersaturation clamping (Td > T)
    const auto sup = HumidityBaseline::reconstruct(12.0, 0.5, 15.0, 0.5);
    FORENSIC_CHECK(sup.dewPointC <= sup.tempC + 1e-12);
    FORENSIC_CHECK(sup.rhPct >= 0.0 && sup.rhPct <= 100.0);
    FORENSIC_CHECK(sup.vpdHpa == 0.0);
    FORENSIC_CHECK(sup.lclMeters == 0.0);
    FORENSIC_CHECK(sup.ci95RhLow >= 0.0 && sup.ci95RhHigh <= 100.0);
    FORENSIC_CHECK(sup.ci95RhLow <= sup.rhPct && sup.rhPct <= sup.ci95RhHigh);

    // 1c. Monte Carlo verification of analytical sigma_RH propagation
    //     Unsaturated regime: T=22 C (sig=0.8), Td=12 C (sig=0.9), rho=0.35
    {
        constexpr int kDraws = 20000;
        const double muT = 22.0, sigT = 0.8;
        const double muTd = 12.0, sigTd = 0.9;
        const double rho = 0.35;

        const auto rec = HumidityBaseline::reconstruct(muT, sigT, muTd, sigTd,
                                                       1013.25, rho);

        std::mt19937_64 rng(101ULL);
        std::normal_distribution<double> norm(0.0, 1.0);
        const double c = std::sqrt(1.0 - rho * rho);

        double sumRh = 0.0;
        double sumRh2 = 0.0;
        int insideCi = 0;
        for (int i = 0; i < kDraws; ++i) {
            const double z1 = norm(rng);
            const double z2 = norm(rng);
            const double tDraw = muT + sigT * z1;
            const double tdDraw = muTd + sigTd * (rho * z1 + c * z2);
            const double rhDraw =
                HumidityBaseline::rhFromTempDewPoint(tDraw, tdDraw);
            sumRh += rhDraw;
            sumRh2 += rhDraw * rhDraw;
            if (rhDraw >= rec.ci95RhLow && rhDraw <= rec.ci95RhHigh) {
                ++insideCi;
            }
        }
        const double mcMean = sumRh / kDraws;
        const double mcStd =
            std::sqrt(std::max(0.0, sumRh2 / kDraws - mcMean * mcMean));
        const double coverage = static_cast<double>(insideCi) / kDraws;

        FORENSIC_CHECK(std::abs(rec.rhPct - mcMean) < 0.5);
        FORENSIC_CHECK(std::abs(rec.rhStdPct - mcStd) < 0.4);
        FORENSIC_CHECK(coverage >= 0.93 && coverage <= 0.97);
    }

    // 1d. Near-saturation regime: T=15 C, Td=14.8 C — bounds remain in [0,100]
    {
        const auto recSat =
            HumidityBaseline::reconstruct(15.0, 0.7, 14.8, 0.7, 1013.25, 0.35);
        FORENSIC_CHECK(recSat.ci95RhLow >= 0.0 && recSat.ci95RhHigh <= 100.0);
        FORENSIC_CHECK(recSat.ci95RhLow <= recSat.rhPct &&
               recSat.rhPct <= recSat.ci95RhHigh);

        const auto recSatCorr = HumidityBaseline::reconstructCorrelated(
            15.0, 0.7, 14.8, 0.7, 0.65);
        FORENSIC_CHECK(recSatCorr.rhStdPct < recSat.rhStdPct);
        FORENSIC_CHECK(recSatCorr.ci95RhLow >= 0.0 &&
                       recSatCorr.ci95RhHigh <= 100.0);
    }

    // 1e. Correlated (T, Td) Monte Carlo verification (20,000 draws) for
    //     reconstructCorrelated + estimateTempTdCorrelation
    {
        constexpr int kDraws = 20000;
        const double muT = 20.0, sigT = 0.85;
        const double muTd = 11.0, sigTd = 0.75;
        const double corrTTd = 0.70;

        const auto recUncorr = HumidityBaseline::reconstructCorrelated(
            muT, sigT, muTd, sigTd, 0.0);
        const auto recCorr = HumidityBaseline::reconstructCorrelated(
            muT, sigT, muTd, sigTd, corrTTd);
        FORENSIC_CHECK(recCorr.rhStdPct < recUncorr.rhStdPct);

        std::mt19937_64 rng(2026ULL);
        std::normal_distribution<double> norm(0.0, 1.0);
        const double c = std::sqrt(1.0 - corrTTd * corrTTd);

        double sumRh = 0.0;
        double sumRh2 = 0.0;
        int insideCi = 0;
        for (int i = 0; i < kDraws; ++i) {
            const double z1 = norm(rng);
            const double z2 = norm(rng);
            const double tDraw = muT + sigT * z1;
            const double tdDraw = muTd + sigTd * (corrTTd * z1 + c * z2);
            const double rhDraw =
                HumidityBaseline::rhFromTempDewPoint(tDraw, tdDraw);
            sumRh += rhDraw;
            sumRh2 += rhDraw * rhDraw;
            if (rhDraw >= recCorr.ci95RhLow && rhDraw <= recCorr.ci95RhHigh) {
                ++insideCi;
            }
        }
        const double mcMean = sumRh / kDraws;
        const double mcStd =
            std::sqrt(std::max(0.0, sumRh2 / kDraws - mcMean * mcMean));
        const double coverage = static_cast<double>(insideCi) / kDraws;

        FORENSIC_CHECK(std::abs(recCorr.rhStdPct - mcStd) < 0.35);
        FORENSIC_CHECK(coverage >= 0.93 && coverage <= 0.97);

        // Empirical correlation estimator: < 12 pairs -> 0.65 default
        std::vector<KrigingSample> tS, tdS;
        for (int i = 0; i < 8; ++i) {
            KrigingSample a, b;
            a.stationId = "S" + std::to_string(i);
            b.stationId = a.stationId;
            a.timestampSec = 1000;
            b.timestampSec = 1000;
            a.value = static_cast<double>(i);
            b.value = static_cast<double>(i);
            tS.push_back(a);
            tdS.push_back(b);
        }
        FORENSIC_CHECK(std::abs(HumidityBaseline::estimateTempTdCorrelation(tS, tdS) - 0.65) < 1e-12);
    }

    std::cout << "[PASS] Psychrometrics, thermodynamics & Monte Carlo sigma_RH UQ\n";
}

// ============================================================================
// 2. Barometric / Hypsometric Physics & QNH vs MSLP Bias
// ============================================================================
void testHypsometricAndQnhPhysics() {
    // 2a. Exact hypsometric round-trip across elevations, temperatures, latitudes
    const double elevs[] = {-200.0, 0.0, 500.0, 1500.0, 3000.0, 5500.0};
    const double temps[] = {-40.0, -10.0, 15.0, 40.0};
    const double lats[] = {-80.0, -45.0, 0.0, 45.0, 80.0};
    const double rhs[] = {std::numeric_limits<double>::quiet_NaN(), 50.0, 90.0};

    for (double z : elevs) {
        const double pBase = PressureBaseline::stdStationPressureHpa(z);
        for (double T : temps) {
            for (double lat : lats) {
                for (double rh : rhs) {
                    const double mslp = PressureBaseline::stationToMslp(
                        pBase, z, T, lat, rh);
                    const double pBack = PressureBaseline::mslpToStation(
                        mslp, z, T, lat, rh);
                    FORENSIC_CHECK(std::isfinite(mslp));
                    FORENSIC_CHECK(std::abs(pBack - pBase) < 1e-10);
                }
            }
        }
    }

    // 2b. Somigliana gravity pole-to-equator monotonicity
    const double gEq = PressureBaseline::gravityMs2(0.0);
    const double gMid = PressureBaseline::gravityMs2(45.0);
    const double gPole = PressureBaseline::gravityMs2(90.0);
    FORENSIC_CHECK(gPole > gMid && gMid > gEq);
    FORENSIC_CHECK(std::abs(gMid - 9.80616) < 1e-4);

    // 2c. QNH vs WMO MSLP divergence at high altitude in extreme temperatures
    const double mslpIsa = PressureBaseline::qnhToMslp(1013.25, 2000.0, 2.0, 45.0);
    FORENSIC_CHECK(std::abs(mslpIsa - 1013.25) < 1.5);

    const double mslpCold =
        PressureBaseline::qnhToMslp(1013.25, 2500.0, -20.0, 46.0);
    FORENSIC_CHECK(mslpCold > 1025.0); // Cold plateau column is denser -> QFF > QNH

    const double mslpHot =
        PressureBaseline::qnhToMslp(1013.25, 2500.0, 35.0, 30.0);
    FORENSIC_CHECK(mslpHot < 1002.0); // Hot plateau column is lighter -> QFF < QNH

    // 2d. Reconstruction physical invariants
    const auto pRec = PressureBaseline::reconstruct(
        -12.0, 2.5, 46.0, 13.0, 1200.0, 1735516800LL, 5.0, 75.0);
    FORENSIC_CHECK(pRec.mslpCi95Low <= pRec.mslpHpa &&
           pRec.mslpHpa <= pRec.mslpCi95High);
    FORENSIC_CHECK(pRec.stationCi95Low <= pRec.stationHpa &&
           pRec.stationHpa <= pRec.stationCi95High);
    FORENSIC_CHECK(pRec.stationHpa < pRec.mslpHpa);
    FORENSIC_CHECK(pRec.airDensityKgM3 > 0.8 && pRec.airDensityKgM3 < 1.4);
    FORENSIC_CHECK(pRec.airMassPressureFactor > 0.7 && pRec.airMassPressureFactor < 1.0);

    std::cout << "[PASS] Hypsometric round-trip, Somigliana g & QNH vs MSLP bias\n";
}

// ============================================================================
// 3. Kriging Exactness, Cholesky Stability & Synthetic GP Calibration
// ============================================================================
void testKrigingExactnessStabilityAndGpCalibration() {
    // 3a. Exact interpolation at zero nugget and zero observation noise
    {
        std::vector<KrigingSample> samples;
        for (int i = 0; i < 15; ++i) {
            KrigingSample s;
            s.stationId = "EX" + std::to_string(i);
            s.latDeg = 45.0 + 0.1 * (i / 4);
            s.lonDeg = 12.0 + 0.12 * (i % 4);
            s.elevationM = 100.0 + 30.0 * i;
            s.value = std::sin(0.5 * i) * 3.0;
            s.noiseVar = 0.0;
            samples.push_back(s);
        }
        VariogramParams vp;
        vp.kernel = KernelType::Matern32;
        vp.nugget = 0.0;
        vp.sill = 4.0;
        vp.rangeKm = 60.0;

        ElevationPrior ep;
        ep.enabled = false;
        ep.useLatitudeBaseline = false;

        LocalKriging krig;
        krig.build(samples, vp, ep);

        for (const auto &s : samples) {
            const KrigingResult r =
                krig.query(s.latDeg, s.lonDeg, s.elevationM, 15);
            FORENSIC_CHECK(r.valid);
            FORENSIC_CHECK(std::abs(r.mean - s.value) < 1e-7);
            FORENSIC_CHECK(r.stdDev < 1e-7);
        }
    }

    // 3b. Cholesky PD stability under duplicate / near-colocated stations
    {
        std::vector<KrigingSample> dupSamples;
        for (int i = 0; i < 6; ++i) {
            KrigingSample s;
            s.stationId = "DUP" + std::to_string(i);
            s.latDeg = (i < 3) ? 46.0 : (46.0 + 0.00001 * i);
            s.lonDeg = (i < 3) ? 13.0 : (13.0 + 0.00001 * i);
            s.elevationM = 200.0;
            s.value = 10.0 + 0.1 * i;
            s.noiseVar = 0.0;
            dupSamples.push_back(s);
        }
        VariogramParams vp;
        vp.kernel = KernelType::Matern32;
        vp.nugget = 0.0;
        vp.sill = 2.0;
        vp.rangeKm = 50.0;

        ElevationPrior ep{false, 0.0, 0.0, false};
        LocalKriging krig;
        krig.build(dupSamples, vp, ep);
        const KrigingResult r = krig.query(46.01, 13.01, 200.0, 6);
        FORENSIC_CHECK(r.valid);
        FORENSIC_CHECK(std::isfinite(r.mean));
        FORENSIC_CHECK(std::isfinite(r.stdDev) && r.stdDev >= 0.0);
    }

    // 3c. Synthetic GP calibration: 250 draws from exact Matern32 GP
    //     Verify E[z] ~ 0, Var(z) ~ 1, and empirical 95% CI coverage in [0.92, 0.98]
    {
        constexpr size_t kObs = 25;
        constexpr size_t kTotal = kObs + 1; // last point is held-out target
        constexpr int kTrials = 250;

        const double sill = 2.5;
        const double nugget = 0.15;
        const double obsNoise = 0.05;
        const double rangeKm = 80.0;

        std::mt19937_64 rng(4242ULL);
        std::uniform_real_distribution<double> uLat(45.2, 46.8);
        std::uniform_real_distribution<double> uLon(11.2, 13.2);

        std::vector<double> lats(kTotal), lons(kTotal);
        std::vector<glm::dvec3> pts(kTotal);
        for (size_t i = 0; i < kObs; ++i) {
            lats[i] = uLat(rng);
            lons[i] = uLon(rng);
            pts[i] = kriging_math::latLonToUnitSphere(lats[i], lons[i]);
        }
        lats[kObs] = 46.0;
        lons[kObs] = 12.2;
        pts[kObs] = kriging_math::latLonToUnitSphere(lats[kObs], lons[kObs]);

        // Joint covariance over (kObs observations, 1 noiseless latent target f_*)
        std::vector<double> Kjoint(kTotal * kTotal, 0.0);
        for (size_t i = 0; i < kTotal; ++i) {
            Kjoint[i * kTotal + i] =
                sill + ((i < kObs) ? (nugget + obsNoise) : 0.0);
            for (size_t j = i + 1; j < kTotal; ++j) {
                const double dKm =
                    kriging_math::chordalDistanceKm(pts[i], pts[j]);
                const double c =
                    sill * kriging_math::evaluateKernel(KernelType::Matern32,
                                                        dKm / rangeKm);
                Kjoint[i * kTotal + j] = c;
                Kjoint[j * kTotal + i] = c;
            }
        }

        std::vector<double> L;
        const bool ok = choleskyLower(Kjoint, kTotal, L);
        FORENSIC_CHECK(ok);

        VariogramParams vp;
        vp.kernel = KernelType::Matern32;
        vp.sill = sill;
        vp.nugget = nugget;
        vp.rangeKm = rangeKm;

        ElevationPrior ep{false, 0.0, 0.0, false};

        std::normal_distribution<double> norm(0.0, 1.0);
        double sumZ = 0.0;
        double sumZ2 = 0.0;
        int inside95 = 0;

        for (int t = 0; t < kTrials; ++t) {
            std::vector<double> w(kTotal);
            for (size_t i = 0; i < kTotal; ++i) w[i] = norm(rng);

            std::vector<double> y(kTotal, 0.0);
            for (size_t i = 0; i < kTotal; ++i) {
                for (size_t j = 0; j <= i; ++j) {
                    y[i] += L[i * kTotal + j] * w[j];
                }
            }

            std::vector<KrigingSample> obs(kObs);
            for (size_t i = 0; i < kObs; ++i) {
                obs[i].stationId = "GP" + std::to_string(i);
                obs[i].latDeg = lats[i];
                obs[i].lonDeg = lons[i];
                obs[i].elevationM = 0.0;
                obs[i].value = y[i];
                obs[i].noiseVar = obsNoise;
            }

            LocalKriging krig;
            krig.build(obs, vp, ep);
            const KrigingResult res =
                krig.query(lats[kObs], lons[kObs], 0.0, static_cast<int>(kObs));
            FORENSIC_CHECK(res.valid && res.stdDev > 0.0);

            const double z = (y[kObs] - res.mean) / res.stdDev;
            sumZ += z;
            sumZ2 += z * z;
            if (y[kObs] >= res.ci95Low && y[kObs] <= res.ci95High) {
                ++inside95;
            }
        }

        const double meanZ = sumZ / kTrials;
        const double varZ =
            sumZ2 / kTrials - meanZ * meanZ;
        const double cov95 = static_cast<double>(inside95) / kTrials;

        FORENSIC_CHECK(std::abs(meanZ) < 0.15);
        FORENSIC_CHECK(varZ >= 0.80 && varZ <= 1.20);
        FORENSIC_CHECK(cov95 >= 0.92 && cov95 <= 0.98);
    }

    std::cout << "[PASS] Kriging exactness, Cholesky stability & GP UQ calibration\n";
}

// ============================================================================
// 4. Log-Normal Wind & Hurdle Precipitation Moments (Monte Carlo)
// ============================================================================
void testLogNormalAndHurdleMoments() {
    // 4a. Shifted log-normal wind moments
    {
        constexpr int kDraws = 50000;
        const double muR = 0.30;
        const double sigR = 0.40;
        const double u10 = 4.0;
        const double u100 = 5.5;

        const WindReconstruction wRec =
            WindBaseline::fromLogRatio(muR, sigR, u10, u100, true);
        const double median100 = std::max(
            0.0, u100 * std::exp(muR) -
                     WindBaseline::kLogRatioEpsMs * (u100 / u10));
        FORENSIC_CHECK(wRec.mean > median100);
        FORENSIC_CHECK(wRec.ci95Low >= 0.0);

        std::mt19937_64 rng(777ULL);
        std::normal_distribution<double> norm(muR, sigR);
        double sum = 0.0, sum2 = 0.0;
        int inside = 0;
        const double offset = WindBaseline::kLogRatioEpsMs * (u100 / u10);
        for (int i = 0; i < kDraws; ++i) {
            const double v = std::max(0.0, u100 * std::exp(norm(rng)) - offset);
            sum += v;
            sum2 += v * v;
            if (v >= wRec.ci95Low && v <= wRec.ci95High) {
                ++inside;
            }
        }
        const double mcMean = sum / kDraws;
        const double mcStd =
            std::sqrt(std::max(0.0, sum2 / kDraws - mcMean * mcMean));
        const double cov = static_cast<double>(inside) / kDraws;

        FORENSIC_CHECK(std::abs(wRec.mean - mcMean) < 0.05);
        FORENSIC_CHECK(std::abs(wRec.stdDev - mcStd) < 0.05);
        FORENSIC_CHECK(cov >= 0.94 && cov <= 0.96);
    }

    // 4b. Hurdle precipitation Law of Total Variance & mixture quantiles
    {
        constexpr int kDraws = 100000;
        const double basePop = 0.35;
        const double muY = 0.40;
        const double sigY = 0.60;
        const double baseRate = 1.5;
        const double eps = PrecipBaseline::kLogRatioEpsMmH;

        const PrecipReconstruction pRec = PrecipBaseline::reconstructHurdle(
            0.0, 0.05, basePop, muY, sigY, baseRate, eps);

        FORENSIC_CHECK(pRec.valid);
        FORENSIC_CHECK(pRec.ci95LowMmH >= 0.0);
        FORENSIC_CHECK(pRec.ci95LowMmH == 0.0); // Since 1 - 0.35 = 0.65 > 0.025
        FORENSIC_CHECK(pRec.stdDevMmH > 0.0);

        std::mt19937_64 rng(888ULL);
        std::bernoulli_distribution bern(basePop);
        std::normal_distribution<double> norm(muY, sigY);
        std::vector<double> draws(kDraws);
        double sum = 0.0, sum2 = 0.0;
        for (int i = 0; i < kDraws; ++i) {
            double r = 0.0;
            if (bern(rng)) {
                r = std::max(0.0, (baseRate + eps) * std::exp(norm(rng)) - eps);
            }
            draws[i] = r;
            sum += r;
            sum2 += r * r;
        }
        const double mcMean = sum / kDraws;
        const double mcStd =
            std::sqrt(std::max(0.0, sum2 / kDraws - mcMean * mcMean));
        std::sort(draws.begin(), draws.end());
        const double mcQ975 = draws[static_cast<size_t>(0.975 * kDraws)];

        FORENSIC_CHECK(std::abs(pRec.expectedMmH - mcMean) < 0.03);
        FORENSIC_CHECK(std::abs(pRec.stdDevMmH - mcStd) < 0.06);
        FORENSIC_CHECK(std::abs(pRec.ci95HighMmH - mcQ975) < 0.15);
    }

    std::cout << "[PASS] Log-normal wind & Hurdle precip Law of Total Variance\n";
}

// ============================================================================
// 5. Solar Geometry & Transposition Conservation
// ============================================================================
void testSolarGeometryAndConservation() {
    HorizonProfile flatHp{};
    flatHp.normal = glm::dvec3(0.0, 0.0, 1.0);
    flatHp.slopeRad = 0.0;
    flatHp.svf = 1.0;
    flatHp.horizonElevRad.fill(0.0);

    // 2025-06-21T12:00:00Z (Summer Solstice solar noon near 0E)
    const int64_t tsNoon = 1750507200LL;
    const double testLats[] = {-35.0, 0.0, 23.4, 46.0, 65.0};
    for (double lat : testLats) {
        const SolarAngles sa = computeSolarAngles(lat, 0.0, tsNoon);
        const double norm = std::sqrt(sa.sunEnu.x * sa.sunEnu.x +
                                      sa.sunEnu.y * sa.sunEnu.y +
                                      sa.sunEnu.z * sa.sunEnu.z);
        FORENSIC_CHECK(std::abs(norm - 1.0) < 1e-12);

        const ClearSkyResult csH =
            evaluateClearSky(lat, 0.0, 200.0, tsNoon, flatHp, false, 20.0);
        const ClearSkyResult csT =
            evaluateClearSky(lat, 0.0, 200.0, tsNoon, flatHp, true, 20.0);
        FORENSIC_CHECK(!csH.inShadow && csH.ghi > 0.0);
        FORENSIC_CHECK(std::abs(csH.ghi - (csH.direct + csH.diffuse)) < 1e-9);
        // Flat terrain (slope = 0) horizontal vs tilted POA must conserve GHI
        // (within ~1 W/m^2 from Bennett refraction between appElevRad and sunEnu)
        FORENSIC_CHECK(std::abs(csT.ghi - csH.ghi) < 1.0);
        // Strictly bounded below extraterrestrial constant (~1361 * 1.035)
        FORENSIC_CHECK(csH.ghi <= 1410.0);
    }

    // Nocturnal strict zero: 2025-06-21T00:00:00Z at (46N, 0E)
    const int64_t tsMidnight = 1750464000LL;
    const ClearSkyResult csNight =
        evaluateClearSky(46.0, 0.0, 200.0, tsMidnight, flatHp, true, 15.0);
    FORENSIC_CHECK(csNight.inShadow);
    FORENSIC_CHECK(csNight.ghi == 0.0 && csNight.direct == 0.0 &&
           csNight.diffuse == 0.0);

    const ClearnessReconstruction recNight = reconstructSolarIrradiance(
        46.0, 0.0, 200.0, tsMidnight, 0.8, 0.1, flatHp, true, 15.0);
    FORENSIC_CHECK(recNight.mean == 0.0 && recNight.stdDev == 0.0 &&
           recNight.ci95High == 0.0);

    std::cout << "[PASS] Solar geometry, transposition conservation & night zero\n";
}

// ============================================================================
// 6. Rare-Event & Extreme-Value Fidelity
// ============================================================================
void testExtremeEventFidelity() {
    // 6a. 50 mm/h convective storm
    {
        const double r = PrecipBaseline::toLogRatio(50.0, 1.0);
        FORENSIC_CHECK(std::isfinite(r) && r > 3.0 && r < 6.0);
        const PrecipReconstruction rec = PrecipBaseline::reconstructHurdle(
            0.9, 0.0, 0.1, r, 0.0, 1.0);
        FORENSIC_CHECK(std::abs(rec.expectedMmH - 50.0) < 0.1);

        // With L1 radar/NWP support >= 0.2 mm/h, Stage 1 QC preserves isolated
        // 50 mm/h convective core surrounded by dry gauges.
        std::vector<PrecipObservation> obs;
        obs.push_back({46.0, 13.0, 100.0, 50.0, 1735516800LL, "CONV", 0.1, true,
                       false, 5.0});
        for (int i = 0; i < 5; ++i) {
            obs.push_back({46.0 + 0.05 * (i + 1), 13.0, 100.0, 0.0,
                           1735516800LL, "DRY" + std::to_string(i), 0.1, true,
                           false, 0.0});
        }
        const auto qcWithL1 = filterPrecipOutliers(obs, 1.0);
        FORENSIC_CHECK(qcWithL1.stuckWetRejected == 0);
        FORENSIC_CHECK(obs.size() == 6);
    }

    // 6b. 35 m/s Bora gust
    {
        const double r = WindBaseline::toLogRatio(35.0, 4.0);
        FORENSIC_CHECK(std::isfinite(r) && r > 1.5);
        const WindReconstruction wRec =
            WindBaseline::fromLogRatio(r, 0.0, 4.0, 5.5, false);
        FORENSIC_CHECK(std::abs(wRec.mean - 35.0) < 1e-6);
    }

    // 6c. 955 hPa deep cyclone (with realistic radial pressure gradient)
    {
        double mslp = 0.0;
        FORENSIC_CHECK(PressureBaseline::normalizeToMslp(955.0, PressureRef::Mslp,
                                                 10.0, 8.0, 55.0, mslp));
        FORENSIC_CHECK(std::abs(mslp - 955.0) < 1e-9);

        std::vector<PressureObsInput> cycloneObs;
        // Core at 955 hPa + 6 surrounding stations forming realistic gradient
        cycloneObs.push_back({"EYE", 55.0, -10.0, 10.0, 955.0, 8.0, 90.0,
                              1735516800LL, 0.09, 0.0, 2, PressureRef::Mslp});
        const double ringPress[] = {968.0, 972.0, 982.0, 988.0, 996.0, 1002.0};
        for (int i = 0; i < 6; ++i) {
            const double ang = i * (kPi / 3.0);
            cycloneObs.push_back({"R" + std::to_string(i),
                                  55.0 + 0.6 * std::sin(ang),
                                  -10.0 + 0.9 * std::cos(ang), 10.0,
                                  ringPress[i], 8.0, 85.0, 1735516800LL, 0.09,
                                  0.0, 2, PressureRef::Mslp});
        }
        size_t rejected = 0;
        const auto ks = PressureBaseline::prepareKrigingSamples(
            cycloneObs, 1735516800LL, &rejected);
        FORENSIC_CHECK(rejected == 0);
        FORENSIC_CHECK(ks.size() == 7);
    }

    // 6d. -18 degC cold pool
    {
        double td = 0.0;
        FORENSIC_CHECK(HumidityBaseline::sanitizeAndConvertToTd(-18.0, 85.0,
                                                        std::nullopt, td));
        FORENSIC_CHECK(td <= -18.0 && td > -25.0);

        const double pStn = PressureBaseline::mslpToStation(
            1025.0, 800.0, -18.0, 46.5, 85.0);
        const double mslpBack = PressureBaseline::stationToMslp(
            pStn, 800.0, -18.0, 46.5, 85.0);
        FORENSIC_CHECK(std::abs(mslpBack - 1025.0) < 1e-10);
    }

    std::cout << "[PASS] Rare-event & extreme-value fidelity\n";
}

} // namespace

int main() {
    testPsychrometricsAndMonteCarloUQ();
    testHypsometricAndQnhPhysics();
    testKrigingExactnessStabilityAndGpCalibration();
    testLogNormalAndHurdleMoments();
    testSolarGeometryAndConservation();
    testExtremeEventFidelity();

    std::cout << "\nALL FORENSIC PHYSICS & MATH AUDIT TESTS PASSED!\n";
    return 0;
}
