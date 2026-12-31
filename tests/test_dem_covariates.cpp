#include "dem_covariates.hpp"
#include "kriging.hpp"
#include "wind_baseline.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <vector>

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kDegToRad = kPi / 180.0;
constexpr double kEarthRadiusM = 6371000.0;

void check(bool cond, const char *msg) {
    if (!cond) {
        std::cerr << "[FAIL] " << msg << '\n';
        std::abort();
    }
}

void testAnalyticTerrainFeaturesAndCache() {
    const double lat0 = 46.0;
    const double lon0 = 12.5;
    const double cosLat0 = std::cos(lat0 * kDegToRad);
    const double mPerDegLat = kEarthRadiusM * kDegToRad;
    const double mPerDegLon = kEarthRadiusM * kDegToRad * cosLat0;

    // 1. Flat plain -> TPI == 0, exposure == 0 across all directions
    {
        auto flatDem = [](double, double) { return 250.0; };
        const DemTerrainFeatures f =
            computeTerrainFeaturesFromSampler(lat0, lon0, flatDem);
        check(f.valid, "Flat terrain features must be valid");
        check(std::abs(f.tpiKm) < 1e-12, "Flat terrain TPI must be 0");
        check(std::abs(f.isoExposureRad) < 1e-12,
              "Flat terrain isoExposureRad must be 0");
        for (double az : {0.0, 45.0, 90.0, 135.0, 180.0, 270.0, 359.0}) {
            check(std::abs(directionalExposureRad(f, az)) < 1e-12,
                  "Flat terrain directional exposure must be 0");
        }
    }

    // 2. Gaussian valley -> negative TPI and negative (sheltered) exposure
    {
        auto valleyDem = [&](double lat, double lon) {
            const double dy = (lat - lat0) * mPerDegLat;
            const double dx = (lon - lon0) * mPerDegLon;
            const double r2 = dx * dx + dy * dy;
            return 1000.0 - 600.0 * std::exp(-r2 / (2.0 * 1500.0 * 1500.0));
        };
        const DemTerrainFeatures f =
            computeTerrainFeaturesFromSampler(lat0, lon0, valleyDem);
        check(f.valid, "Valley terrain features must be valid");
        check(f.tpiKm < -0.25, "Valley TPI must be strongly negative");
        check(f.isoExposureRad < -0.10,
              "Valley isotropic exposure must be negative (sheltered)");
    }

    // 3. Gaussian ridge/peak -> positive TPI and positive (exposed) exposure
    {
        auto ridgeDem = [&](double lat, double lon) {
            const double dy = (lat - lat0) * mPerDegLat;
            const double dx = (lon - lon0) * mPerDegLon;
            const double r2 = dx * dx + dy * dy;
            return 400.0 + 600.0 * std::exp(-r2 / (2.0 * 1500.0 * 1500.0));
        };
        const DemTerrainFeatures f =
            computeTerrainFeaturesFromSampler(lat0, lon0, ridgeDem);
        check(f.valid, "Ridge terrain features must be valid");
        check(f.tpiKm > 0.25, "Ridge TPI must be strongly positive");
        check(f.isoExposureRad > 0.05,
              "Ridge isotropic exposure must be positive (exposed)");
    }

    // 4. East-sloping ramp (higher to the West, lower to the East):
    //    Wind FROM East (90 deg) blows from lower terrain -> exposed (> 0).
    //    Wind FROM West (270 deg) blows over higher ridge -> sheltered (< 0).
    {
        auto rampDem = [&](double, double lon) {
            const double dx = (lon - lon0) * mPerDegLon;
            return 500.0 - 0.15 * dx;
        };
        const DemTerrainFeatures f =
            computeTerrainFeaturesFromSampler(lat0, lon0, rampDem);
        check(f.valid, "Ramp terrain features must be valid");
        check(std::abs(f.tpiKm) < 1e-6, "Uniform ramp TPI must be ~0");
        const double expEast = directionalExposureRad(f, 90.0);
        const double expWest = directionalExposureRad(f, 270.0);
        const double expIso = directionalExposureRad(
            f, std::numeric_limits<double>::quiet_NaN());
        check(expEast > 0.10,
              "Wind from downslope East must be exposed (> +0.10 rad)");
        check(expWest < -0.10,
              "Wind from upslope West must be sheltered (< -0.10 rad)");
        check(std::abs(expIso - f.isoExposureRad) < 1e-12,
              "NaN wind direction must fall back to isoExposureRad");
    }

    // 5. DemCovariateCache hit/miss and LRU eviction
    {
        DemCovariateCache cache(2);
        int calls = 0;
        auto compute = [&]() {
            ++calls;
            DemTerrainFeatures f{};
            f.tpiKm = static_cast<double>(calls);
            f.valid = true;
            return f;
        };
        const auto f1 = cache.getOrCompute(46.0001, 12.5001, 10, compute);
        const auto f1Hit = cache.getOrCompute(46.0002, 12.5002, 10, compute);
        check(calls == 1 && f1.tpiKm == f1Hit.tpiKm,
              "Nearby quantized query must hit DemCovariateCache");

        cache.getOrCompute(46.10, 12.50, 10, compute);
        check(calls == 2 && cache.size() == 2, "Second distinct entry cached");

        cache.getOrCompute(46.20, 12.50, 10, compute);
        check(calls == 3 && cache.size() == 2,
              "LRU cache must evict oldest entry at capacity");
    }

    std::cout << "[PASS] Analytic terrain features (flat/valley/ridge/ramp) & LRU cache\n";
}

void testFlatTerrainAndCollinearityDegeneracy() {
    std::vector<KrigingSample> flatSamples;
    std::vector<KrigingSample> colinSamples;
    const int64_t t0 = 1700000000;

    for (int i = 0; i < 16; ++i) {
        const double lat = 45.8 + 0.06 * (i / 4);
        const double lon = 12.0 + 0.07 * (i % 4);
        const double val = 1.5 * std::sin(0.4 * i) + 0.3 * std::cos(0.7 * i);

        KrigingSample sf{};
        sf.latDeg = lat;
        sf.lonDeg = lon;
        sf.elevationM = 120.0;
        sf.value = val;
        sf.timestampSec = t0;
        sf.stationId = "F" + std::to_string(i);
        sf.noiseVar = 0.05;
        sf.covariates = {0.42, 0.0, 0.0}; // constant covariate (flat terrain)
        sf.numCovariates = 1;
        flatSamples.push_back(sf);

        KrigingSample sc = sf;
        const double c0 = -0.3 + 0.04 * i;
        sc.covariates = {c0, 2.0 * c0, -0.5 * c0}; // 100% collinear
        sc.numCovariates = 3;
        sc.value = val + 4.0 * c0;
        colinSamples.push_back(sc);
    }

    VariogramParams vp{};
    vp.kernel = KernelType::Matern32;
    vp.nugget = 0.10;
    vp.sill = 2.0;
    vp.rangeKm = 60.0;
    vp.timeRangeHours = 4.0;

    // 1. Flat/constant covariate -> exact zero effect vs Ordinary Kriging
    {
        ElevationPrior epOff{false, 0.0, 0.0, false};
        ElevationPrior epOn{false, 0.0, 0.0, false};
        epOn.covariatePriorStd = {6.0, 0.0, 0.0};
        epOn.numCovariates = 1;

        LocalKriging lkOff, lkOn;
        lkOff.build(flatSamples, vp, epOff);
        lkOn.build(flatSamples, vp, epOn);

        const double qCov[1] = {0.42};
        const KrigingResult rOff = lkOff.query(45.92, 12.14, 120.0, 16);
        const KrigingResult rOn =
            lkOn.query(45.92, 12.14, 120.0, 16, qCov, 1);
        check(rOff.valid && rOn.valid, "Flat terrain queries must be valid");
        check(std::abs(rOn.mean - rOff.mean) < 1e-11,
              "Constant/flat covariate must have exact zero effect on mean");
        check(std::abs(rOn.stdDev - rOff.stdDev) < 1e-11,
              "Constant/flat covariate must have exact zero effect on stdDev");
    }

    // 2. 100% collinear covariates -> SPD ridge stays finite and well-conditioned
    {
        ElevationPrior epCol{false, 0.0, 0.0, false};
        epCol.covariatePriorStd = {6.0, 6.0, 6.0};
        epCol.numCovariates = 3;

        LocalKriging lkCol;
        lkCol.build(colinSamples, vp, epCol);

        const double qC = 0.15;
        const double qCov[3] = {qC, 2.0 * qC, -0.5 * qC};
        const KrigingResult r =
            lkCol.query(45.92, 12.14, 120.0, 16, qCov, 3);
        check(r.valid && std::isfinite(r.mean) && std::isfinite(r.stdDev) &&
                  r.stdDev > 0.0 && r.stdDev < 5.0,
              "Collinear covariates must degrade gracefully under ridge prior");
    }

    std::cout << "[PASS] Flat-terrain zero-effect & collinearity stability\n";
}

void testZeroNuggetExactInterpolationWithMultiCovariates() {
    std::vector<KrigingSample> samples;
    const int64_t t0 = 1700000000;
    for (int i = 0; i < 12; ++i) {
        KrigingSample s{};
        s.latDeg = 46.0 + 0.05 * (i / 3);
        s.lonDeg = 12.0 + 0.06 * (i % 3);
        s.elevationM = 200.0 + 110.0 * i;
        s.value = -5.0 + 1.2 * std::sin(0.6 * i) + 0.4 * i;
        s.timestampSec = t0;
        s.stationId = "Z" + std::to_string(i);
        s.noiseVar = 0.0;
        s.covariates = {-0.4 + 0.08 * i, 0.2 * std::cos(i), -0.1 * std::sin(i)};
        s.numCovariates = 3;
        samples.push_back(s);
    }

    VariogramParams vp{};
    vp.kernel = KernelType::Matern32;
    vp.nugget = 0.0;
    vp.sill = 4.0;
    vp.rangeKm = 80.0;
    vp.timeRangeHours = 4.0;

    // Enable elevPrior + all 3 extra covariates (p = 4 total)
    ElevationPrior ep{};
    ep.enabled = true;
    ep.priorSlopePerKm = -6.5;
    ep.priorStdPerKm = 4.0;
    ep.useLatitudeBaseline = false;
    ep.covariatePriorStd = {6.0, 4.0, 2.0};
    ep.numCovariates = 3;

    LocalKriging lk;
    lk.build(samples, vp, ep);

    for (const auto &s : samples) {
        const KrigingResult r1 = lk.query(s.latDeg, s.lonDeg, s.elevationM, 12,
                                          s.covariates.data(), s.numCovariates);
        const KrigingResult r2 = lk.querySpatioTemporal(
            s.latDeg, s.lonDeg, s.elevationM, t0, samples, 12,
            s.covariates.data(), s.numCovariates);
        check(r1.valid && std::abs(r1.mean - s.value) < 1e-6 &&
                  r1.stdDev < 1e-6,
              "Zero-nugget spatial query must remain exact with 4 covariates");
        check(r2.valid && std::abs(r2.mean - s.value) < 1e-6 &&
                  r2.stdDev < 1e-6,
              "Zero-nugget ST query must remain exact with 4 covariates");
    }

    std::cout << "[PASS] Exact zero-nugget interpolation preserved with p=4 covariates\n";
}

void testColdAirPoolTpiAndExtremePreservation() {
    // Nighttime Alpine inversion: ridges at -9 C, valleys down to -18 C.
    // T_anom = 12.0 * TPI_km + small spatial noise.
    std::mt19937_64 rng(20260101ULL);
    std::normal_distribution<double> noise(0.0, 0.35);
    const int64_t t0 = 1700000000;

    std::vector<KrigingSample> samples;
    for (int i = 0; i < 20; ++i) {
        const double lat = 46.1 + 0.05 * (i / 5);
        const double lon = 11.4 + 0.05 * (i % 5);
        // Alternating valley and ridge stations
        const double tpiKm = (i % 2 == 0) ? (-0.45 + 0.03 * (i % 5))
                                          : (0.35 - 0.02 * (i % 5));
        KrigingSample s{};
        s.latDeg = lat;
        s.lonDeg = lon;
        s.elevationM = 800.0 + tpiKm * 1000.0;
        s.value = -13.0 + 12.0 * tpiKm + noise(rng);
        s.timestampSec = t0;
        s.stationId = "CP_" + std::to_string(i);
        s.noiseVar = 0.04;
        s.covariates = {tpiKm, 0.0, 0.0};
        s.numCovariates = 1;
        samples.push_back(s);
    }

    // Add a genuine -18.0 C deep valley cold-air pool station (tpi = -0.42 km)
    KrigingSample coldPool{};
    coldPool.latDeg = 46.22;
    coldPool.lonDeg = 11.52;
    coldPool.elevationM = 600.0;
    coldPool.value = -18.0;
    coldPool.timestampSec = t0;
    coldPool.stationId = "COLD_POOL_18";
    coldPool.noiseVar = 0.02;
    coldPool.covariates = {-0.42, 0.0, 0.0};
    coldPool.numCovariates = 1;
    samples.push_back(coldPool);

    VariogramParams vp{};
    vp.kernel = KernelType::Matern32;
    vp.nugget = 0.10;
    vp.sill = 2.0;
    vp.rangeKm = 40.0;
    vp.timeRangeHours = 4.0;

    ElevationPrior epNoTpi{false, 0.0, 0.0, false};
    ElevationPrior epTpi{false, 0.0, 0.0, false};
    epTpi.covariatePriorStd = {6.0, 0.0, 0.0};
    epTpi.numCovariates = 1;

    LocalKriging lkNoTpi, lkTpi;
    lkNoTpi.build(samples, vp, epNoTpi);
    lkTpi.build(samples, vp, epTpi);

    const LoocvMetrics mNoTpi = lkNoTpi.evaluateSpatioTemporalLOOCV(samples);
    const LoocvMetrics mTpi = lkTpi.evaluateSpatioTemporalLOOCV(samples);
    check(mNoTpi.valid && mTpi.valid, "Cold-pool LOOCV metrics must be valid");
    check(mTpi.rmse < mNoTpi.rmse * 0.55,
          "TPI covariate must substantially reduce LOOCV RMSE during inversion");

    // Held-out valley query (TPI = -0.45 km -> true ~ -18.4 C)
    const double qTpi = -0.45;
    const KrigingResult rNoTpi =
        lkNoTpi.querySpatioTemporal(46.175, 11.475, 650.0, t0, samples, 24);
    const KrigingResult rTpi = lkTpi.querySpatioTemporal(
        46.175, 11.475, 650.0, t0, samples, 24, &qTpi, 1);
    check(rTpi.valid && rNoTpi.valid, "Held-out valley query must be valid");
    check(rTpi.mean < -16.5 && rTpi.mean < rNoTpi.mean - 2.5,
          "TPI Kriging must capture deep valley cold pool without clipping");

    // Query directly at the -18 C station: genuine extreme preserved
    const double cpCov = coldPool.covariates[0];
    const KrigingResult rAtPool = lkTpi.querySpatioTemporal(
        coldPool.latDeg, coldPool.lonDeg, coldPool.elevationM, t0, samples, 24,
        &cpCov, 1);
    check(rAtPool.valid && rAtPool.mean < -17.0,
          "-18 C cold pool extreme must never be artificially clipped");

    std::cout << "[PASS] Valley cold-air pool TPI (LOOCV RMSE " << mNoTpi.rmse
              << " -> " << mTpi.rmse << " C, cold pool pred=" << rAtPool.mean
              << " C)\n";
}

void testWindExposureAndBoraGustPreservation() {
    std::mt19937_64 rng(20260202ULL);
    std::normal_distribution<double> noise(0.0, 0.08);
    const int64_t t0 = 1700000000;

    std::vector<KrigingSample> samples;
    for (int i = 0; i < 20; ++i) {
        const double lat = 45.5 + 0.10 * (i / 5);
        const double lon = 13.5 + 0.10 * (i % 5);
        const double expRad = (i % 2 == 0) ? -0.25 : 0.25;
        KrigingSample s{};
        s.latDeg = lat;
        s.lonDeg = lon;
        s.elevationM = (i % 2 == 0) ? 80.0 : 420.0;
        s.value = 2.4 * expRad + noise(rng); // wind log-ratio
        s.timestampSec = t0;
        s.stationId = "W_" + std::to_string(i);
        s.noiseVar = 0.005;
        s.covariates = {expRad, 0.0, 0.0};
        s.numCovariates = 1;
        samples.push_back(s);
    }

    // Add a genuine 35 m/s Bora gust on an exposed ridge (base10m = 4.0 m/s)
    const double boraLogRatio = WindBaseline::toLogRatio(35.0, 4.0);
    KrigingSample bora{};
    bora.latDeg = 45.65;
    bora.lonDeg = 13.75;
    bora.elevationM = 450.0;
    bora.value = boraLogRatio;
    bora.timestampSec = t0;
    bora.stationId = "BORA_35";
    bora.noiseVar = 0.002;
    bora.covariates = {0.30, 0.0, 0.0};
    bora.numCovariates = 1;
    samples.push_back(bora);

    VariogramParams vp{};
    vp.kernel = KernelType::Matern32;
    vp.nugget = 0.005;
    vp.sill = 0.35;
    vp.rangeKm = 30.0;
    vp.timeRangeHours = 4.0;

    ElevationPrior epNoExp{false, 0.0, 0.0, false};
    ElevationPrior epExp{false, 0.0, 0.0, false};
    epExp.covariatePriorStd = {2.0, 0.0, 0.0};
    epExp.numCovariates = 1;

    LocalKriging lkNoExp, lkExp;
    lkNoExp.build(samples, vp, epNoExp);
    lkExp.build(samples, vp, epExp);

    const LoocvMetrics mNoExp = lkNoExp.evaluateSpatioTemporalLOOCV(samples);
    const LoocvMetrics mExp = lkExp.evaluateSpatioTemporalLOOCV(samples);
    check(mNoExp.valid && mExp.valid, "Wind exposure LOOCV must be valid");
    check(mExp.rmse < mNoExp.rmse * 0.70,
          "Exposure covariate must reduce wind log-ratio LOOCV RMSE");

    // Query directly at 35 m/s Bora station -> high wind speed preserved
    // (unclipped by covariate regression; exact 35 m/s at zero nugget).
    const double boraExp = bora.covariates[0];
    const KrigingResult rBora = lkExp.querySpatioTemporal(
        bora.latDeg, bora.lonDeg, bora.elevationM, t0, samples, 24, &boraExp,
        1);
    const WindReconstruction wBora =
        WindBaseline::fromLogRatio(rBora.mean, 0.0, 4.0, 4.0, false);
    check(rBora.valid && wBora.mean > 15.0,
          "35 m/s Bora gust must remain strongly elevated under noisy GP");

    // Exact 35.0 m/s preservation when observation noise & nugget are zero
    VariogramParams vpExact = vp;
    vpExact.nugget = 0.0;
    std::vector<KrigingSample> exactSamples = samples;
    for (auto &s : exactSamples) s.noiseVar = 0.0;
    LocalKriging lkExact;
    lkExact.build(exactSamples, vpExact, epExp);
    const KrigingResult rBoraExact = lkExact.querySpatioTemporal(
        bora.latDeg, bora.lonDeg, bora.elevationM, t0, exactSamples, 24,
        &boraExp, 1);
    const WindReconstruction wBoraExact =
        WindBaseline::fromLogRatio(rBoraExact.mean, 0.0, 4.0, 4.0, false);
    check(rBoraExact.valid && std::abs(wBoraExact.mean - 35.0) < 1e-4,
          "35 m/s Bora gust must be recovered exactly at zero nugget");

    std::cout << "[PASS] Wind directional exposure (LOOCV RMSE " << mNoExp.rmse
              << " -> " << mExp.rmse << " log_ratio, Bora pred=" << wBora.mean
              << " m/s)\n";
}

} // namespace

int main() {
    testAnalyticTerrainFeaturesAndCache();
    testFlatTerrainAndCollinearityDegeneracy();
    testZeroNuggetExactInterpolationWithMultiCovariates();
    testColdAirPoolTpiAndExtremePreservation();
    testWindExposureAndBoraGustPreservation();
    std::cout << "ALL DEM COVARIATES TESTS PASSED!\n";
    return 0;
}
