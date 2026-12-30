#pragma once

#include "kriging.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <random>
#include <string>
#include <thread>
#include <vector>

namespace kriging_tests {

inline void checkCond(bool cond, const char *expr, const char *file, int line) {
    if (!cond) {
        std::cerr << "[FAIL] " << file << ":" << line << ": " << expr << '\n';
        std::exit(1);
    }
}

#define KRIGING_CHECK(cond)                                                    \
    ::kriging_tests::checkCond((cond), #cond, __FILE__, __LINE__)

inline void testSphereKDTreeExactness() {
    std::mt19937_64 rng(12345ULL);
    std::uniform_real_distribution<double> uLat(-1.0, 1.0);
    std::uniform_real_distribution<double> uLon(-180.0, 180.0);

    constexpr size_t kNumPoints = 500;
    std::vector<glm::dvec3> pts;
    pts.reserve(kNumPoints);
    for (size_t i = 0; i < kNumPoints; ++i) {
        const double latDeg = std::asin(uLat(rng)) * (180.0 / 3.14159265358979323846);
        const double lonDeg = uLon(rng);
        pts.push_back(kriging_math::latLonToUnitSphere(latDeg, lonDeg));
    }

    SphereKDTree tree;
    tree.build(pts);
    KRIGING_CHECK(tree.size() == kNumPoints);

    const int kValues[] = {1, 5, 16, 24, 50};
    for (int q = 0; q < 40; ++q) {
        const double qLat =
            std::asin(uLat(rng)) * (180.0 / 3.14159265358979323846);
        const double qLon = uLon(rng);
        const glm::dvec3 qPt = kriging_math::latLonToUnitSphere(qLat, qLon);

        // Brute force reference
        std::vector<std::pair<double, size_t>> brute;
        brute.reserve(kNumPoints);
        for (size_t i = 0; i < kNumPoints; ++i) {
            brute.emplace_back(kriging_math::chordalDistance(qPt, pts[i]), i);
        }
        std::sort(brute.begin(), brute.end());

        for (int k : kValues) {
            const auto res = tree.knnQuery(qPt, k);
            KRIGING_CHECK(res.size() == static_cast<size_t>(k));
            for (int i = 0; i < k; ++i) {
                KRIGING_CHECK(res[i].index == brute[i].second);
                KRIGING_CHECK(std::abs(res[i].chordalDist - brute[i].first) <
                              1e-12);
            }
        }
    }

    std::cout << "[PASS] 3D KD-tree exactness vs brute force (500 S^2 points)\n";
}

inline void testExactInterpolationAndUncertaintyMonotonicity() {
    const std::vector<KrigingSample> stations = {
        {45.4642, 9.1900, 120.0, 18.5, 0, "LIML"},
        {46.0200, 8.9500, 280.0, 16.8, 0, "LSZA"},
        {45.0703, 7.6869, 240.0, 17.2, 0, "LIMF"},
        {44.4949, 11.3426, 54.0, 19.6, 0, "LIPE"},
        {45.4408, 12.3155, 2.0, 19.1, 0, "LIPZ"},
        {47.3769, 8.5417, 432.0, 13.4, 0, "LSZH"},
        {46.2044, 6.1432, 430.0, 14.9, 0, "LSGG"},
        {43.7696, 11.2558, 50.0, 21.0, 0, "LIRQ"},
    };

    for (KernelType kernel :
         {KernelType::Matern32, KernelType::Exponential, KernelType::Spherical}) {
        VariogramParams vp;
        vp.kernel = kernel;
        vp.nugget = 0.0;
        vp.sill = 9.0;
        vp.rangeKm = 400.0;

        ElevationPrior ep;
        ep.enabled = true;
        ep.priorSlopePerKm = -6.5;
        ep.priorStdPerKm = 4.0;
        ep.useLatitudeBaseline = true;

        LocalKriging krig;
        krig.build(stations, vp, ep);
        KRIGING_CHECK(krig.isBuilt());

        // Exact interpolation at every station location
        for (const auto &s : stations) {
            const KrigingResult r =
                krig.query(s.latDeg, s.lonDeg, s.elevationM, 8);
            KRIGING_CHECK(r.valid);
            KRIGING_CHECK(std::abs(r.mean - s.value) < 1e-4);
            KRIGING_CHECK(r.stdDev < 1e-3);
            KRIGING_CHECK(r.nearestKm < 1e-6);
            KRIGING_CHECK(r.ci95Low <= r.mean && r.mean <= r.ci95High);
        }

        // Uncertainty monotonicity at constant elevation moving away from Milan
        const KrigingResult atStation = krig.query(45.4642, 9.1900, 120.0, 8);
        const KrigingResult nearStation = krig.query(45.65, 9.40, 120.0, 8);
        const KrigingResult midDist = krig.query(45.0, 14.5, 120.0, 8);
        const KrigingResult farOcean = krig.query(30.0, -40.0, 120.0, 8);

        KRIGING_CHECK(atStation.stdDev < nearStation.stdDev);
        KRIGING_CHECK(nearStation.stdDev < midDist.stdDev);
        KRIGING_CHECK(midDist.stdDev < farOcean.stdDev);
    }

    std::cout << "[PASS] Exact interpolation (nugget=0) & uncertainty "
                 "monotonicity across all 3 kernels\n";
}

inline void testElevationLapseRateAndInversionRecovery() {
    struct StationCoord {
        double lat;
        double lon;
        double elevM;
        const char *id;
    };

    // Synthetic Alps network: mix of valley (~350-650m) and mountain (~1800-3100m)
    const StationCoord alpsCoords[] = {
        {46.22, 7.36, 480.0, "SION"},   {46.30, 7.88, 650.0, "VISP"},
        {46.69, 7.86, 570.0, "INTR"},   {46.85, 9.53, 590.0, "CHUR"},
        {46.50, 8.80, 420.0, "BIAS"},   {46.17, 8.79, 360.0, "LOCA"},
        {46.40, 8.15, 620.0, "BRIG"},   {46.60, 8.55, 450.0, "ALTD"},
        {46.55, 7.98, 3100.0, "JUNG"},  {46.02, 7.75, 2800.0, "ZMTG"},
        {46.50, 9.84, 2100.0, "SMOR"},  {46.46, 8.56, 2100.0, "GOTT"},
        {46.66, 8.33, 2400.0, "TITL"},  {46.35, 7.60, 2200.0, "CRAN"},
        {46.75, 9.10, 1950.0, "FLIM"},  {46.58, 8.95, 2600.0, "OBER"},
    };

    auto runCase = [&](double trueBaseC, double trueLapsePerKm,
                       const char *label) {
        std::vector<KrigingSample> samples;
        for (const auto &c : alpsCoords) {
            const double elevKm = c.elevM * 1e-3;
            const double tempC = trueBaseC + trueLapsePerKm * elevKm;
            samples.push_back(
                KrigingSample{c.lat, c.lon, c.elevM, tempC, 0, c.id});
        }

        VariogramParams vp;
        vp.kernel = KernelType::Matern32;
        vp.nugget = 0.05;
        vp.sill = 4.0;
        vp.rangeKm = 350.0;

        ElevationPrior ep;
        ep.enabled = true;
        ep.priorSlopePerKm = -6.5; // Always standard atmospheric prior
        ep.priorStdPerKm = 4.0;
        ep.useLatitudeBaseline = false;

        LocalKriging krig;
        krig.build(samples, vp, ep);

        const double qElevM = 2500.0;
        const KrigingResult r = krig.query(46.52, 8.40, qElevM, 16);
        const double expectedTemp = trueBaseC + trueLapsePerKm * (qElevM * 1e-3);

        KRIGING_CHECK(r.valid);
        KRIGING_CHECK(std::abs(r.localLapsePerKm - trueLapsePerKm) < 0.25);
        KRIGING_CHECK(std::abs(r.mean - expectedTemp) < 0.35);

        std::cout << "[PASS] Alps elevation recovery (" << label
                  << "): true=" << trueLapsePerKm
                  << " C/km, recovered=" << r.localLapsePerKm
                  << " C/km, err=" << std::abs(r.mean - expectedTemp) << " C\n";
    };

    // Standard atmospheric lapse rate (-6.5 C/km)
    runCase(18.0, -6.5, "standard -6.5 C/km");
    // Winter temperature inversion (+4.0 C/km) despite -6.5 C/km prior!
    runCase(-4.0, +4.0, "winter inversion +4.0 C/km");

    // Verify elevation extrapolation uncertainty when only valley stations exist
    std::vector<KrigingSample> valleyOnly;
    for (int i = 0; i < 8; ++i) {
        const auto &c = alpsCoords[i];
        valleyOnly.push_back(KrigingSample{
            c.lat, c.lon, 500.0, 15.0 - 6.5 * 0.5, 0, c.id});
    }
    VariogramParams vp;
    vp.nugget = 0.05;
    vp.sill = 4.0;
    vp.rangeKm = 350.0;
    ElevationPrior ep;
    ep.enabled = true;
    ep.priorSlopePerKm = -6.5;
    ep.priorStdPerKm = 4.0;
    ep.useLatitudeBaseline = false;

    LocalKriging valleyKrig;
    valleyKrig.build(valleyOnly, vp, ep);
    const KrigingResult atValley = valleyKrig.query(46.50, 8.40, 500.0, 8);
    const KrigingResult atPeak = valleyKrig.query(46.50, 8.40, 3000.0, 8);
    KRIGING_CHECK(atPeak.stdDev > atValley.stdDev + 5.0);
    std::cout << "[PASS] Elevation extrapolation uncertainty (valley std="
              << atValley.stdDev << " C, peak std=" << atPeak.stdDev << " C)\n";
}

inline void testSpatioTemporalUnsyncedTimestamps() {
    // Three nearby stations with unsynced reporting cadences (10m, 15m, 30m)
    // observing a smooth diurnal temperature wave + elevation lapse rate.
    const int64_t t0 = 1766700000LL;
    auto trueTemp = [&](double elevM, int64_t ts) {
        const double hours = static_cast<double>(ts - t0) / 3600.0;
        const double diurnal =
            12.0 + 6.0 * std::sin(2.0 * 3.14159265358979323846 * hours / 24.0);
        return diurnal - 6.5 * (elevM * 1e-3);
    };

    struct StationSpec {
        double lat;
        double lon;
        double elevM;
        int cadenceMin;
        int offsetMin;
        const char *id;
    };

    const StationSpec specs[] = {
        {45.46, 9.19, 120.0, 10, 2, "ST10"},
        {45.52, 9.35, 250.0, 15, 7, "ST15"},
        {45.38, 9.05, 80.0, 30, 13, "ST30"},
        {45.60, 9.10, 620.0, 20, 5, "ST20"},
    };

    std::vector<KrigingSample> history;
    for (const auto &sp : specs) {
        for (int min = sp.offsetMin; min <= 12 * 60; min += sp.cadenceMin) {
            const int64_t ts = t0 + static_cast<int64_t>(min) * 60;
            history.push_back(KrigingSample{
                sp.lat, sp.lon, sp.elevM, trueTemp(sp.elevM, ts), ts, sp.id});
        }
    }

    VariogramParams vp;
    vp.kernel = KernelType::Matern32;
    vp.nugget = 0.01;
    vp.sill = 16.0;
    vp.rangeKm = 250.0;
    vp.timeRangeHours = 4.0;

    ElevationPrior ep;
    ep.enabled = true;
    ep.priorSlopePerKm = -6.5;
    ep.priorStdPerKm = 4.0;
    ep.useLatitudeBaseline = false;

    LocalKriging krig;
    krig.setVariogramParams(vp);
    krig.setElevationPrior(ep);

    // Query at unsynced intermediate timestamps
    for (int hour : {2, 5, 8, 10}) {
        const int64_t tQuery = t0 + static_cast<int64_t>(hour) * 3600 + 4 * 60;
        const double qElevM = 300.0;
        const KrigingResult r =
            krig.querySpatioTemporal(45.48, 9.20, qElevM, tQuery, history);
        const double expected = trueTemp(qElevM, tQuery);

        KRIGING_CHECK(r.valid);
        KRIGING_CHECK(std::abs(r.mean - expected) < 0.35);
        KRIGING_CHECK(r.stdDev > 0.0 && r.stdDev < 2.0);
        KRIGING_CHECK(r.ci95Low <= r.mean && r.mean <= r.ci95High);
    }

    // Querying far outside the observed time window should increase uncertainty
    const KrigingResult insideWin =
        krig.querySpatioTemporal(45.48, 9.20, 300.0, t0 + 6 * 3600, history);
    const KrigingResult farFuture =
        krig.querySpatioTemporal(45.48, 9.20, 300.0, t0 + 36 * 3600, history);
    KRIGING_CHECK(farFuture.stdDev > insideWin.stdDev);

    std::cout << "[PASS] Spatio-temporal kriging with unsynced 10m/15m/20m/30m "
                 "timestamps\n";
}

inline void testEmpiricalVariogramFit() {
    std::mt19937_64 rng(777ULL);
    std::uniform_real_distribution<double> uLat(35.0, 55.0);
    std::uniform_real_distribution<double> uLon(-5.0, 20.0);
    std::normal_distribution<double> noise(0.0, 0.3);

    std::vector<KrigingSample> samples;
    for (int i = 0; i < 120; ++i) {
        const double lat = uLat(rng);
        const double lon = uLon(rng);
        const double val =
            15.0 + 4.0 * std::sin(lat * 0.25) * std::cos(lon * 0.25) +
            noise(rng);
        samples.push_back(KrigingSample{lat, lon, 100.0, val, 0,
                                        "S" + std::to_string(i)});
    }

    LocalKriging krig;
    krig.build(samples);
    const VariogramParams fitted = krig.fitVariogram();
    KRIGING_CHECK(std::isfinite(fitted.nugget) && fitted.nugget >= 0.0);
    KRIGING_CHECK(std::isfinite(fitted.sill) && fitted.sill > 0.0);
    KRIGING_CHECK(std::isfinite(fitted.rangeKm) && fitted.rangeKm >= 10.0 &&
                  fitted.rangeKm <= 5000.0);

    std::cout << "[PASS] Empirical variogram fit (nugget=" << fitted.nugget
              << ", sill=" << fitted.sill << ", rangeKm=" << fitted.rangeKm
              << ")\n";
}

inline void testConcurrentQueries() {
    std::mt19937_64 rng(999ULL);
    std::uniform_real_distribution<double> uLat(-60.0, 60.0);
    std::uniform_real_distribution<double> uLon(-180.0, 180.0);

    std::vector<KrigingSample> samples;
    samples.reserve(200);
    for (int i = 0; i < 200; ++i) {
        const double lat = uLat(rng);
        const double lon = uLon(rng);
        samples.push_back(KrigingSample{lat, lon, 100.0,
                                        25.0 * std::cos(lat * 0.01745329), 0,
                                        "T" + std::to_string(i)});
    }

    LocalKriging krig;
    krig.build(samples);

    constexpr int kThreads = 4;
    std::vector<std::thread> threads;
    std::vector<int> okCounts(kThreads, 0);
    for (int t = 0; t < kThreads; ++t) {
        threads.emplace_back([&, t]() {
            int ok = 0;
            for (int i = 0; i < 64; ++i) {
                const double lat = -50.0 + static_cast<double>(t * 25 + i % 20);
                const double lon = -160.0 + static_cast<double>(i * 5);
                const KrigingResult r = krig.query(lat, lon, 250.0, 24);
                if (r.valid && std::isfinite(r.mean) &&
                    std::isfinite(r.stdDev)) {
                    ++ok;
                }
            }
            okCounts[t] = ok;
        });
    }
    for (auto &th : threads) {
        th.join();
    }
    for (int t = 0; t < kThreads; ++t) {
        KRIGING_CHECK(okCounts[t] == 64);
    }

    std::cout << "[PASS] Thread-safe concurrent LocalKriging::query() ("
              << kThreads << " threads x 64 queries)\n";
}

inline void testConformalAndHeteroscedasticUQ() {
    // 1. Exact zero-nugget interpolation preserved even with conformalScale != 1
    {
        std::vector<KrigingSample> stations = {
            {45.4642, 9.1900, 120.0, 18.5, 1000, "S0", 0.0},
            {46.0200, 8.9500, 120.0, 16.8, 1000, "S1", 0.0},
            {45.0703, 7.6869, 120.0, 17.2, 1000, "S2", 0.0},
            {44.4949, 11.3426, 120.0, 19.6, 1000, "S3", 0.0},
            {45.4408, 12.3155, 120.0, 19.1, 1000, "S4", 0.0},
        };
        VariogramParams vp{};
        vp.nugget = 0.0;
        vp.sill = 4.0;
        vp.rangeKm = 150.0;
        vp.timeRangeHours = 4.0;

        LocalKriging lk;
        lk.build(stations, vp, ElevationPrior{false, 0.0, 0.0, false});
        lk.setConformalScale(1.45);

        const KrigingResult rSpatial =
            lk.query(stations[0].latDeg, stations[0].lonDeg, 120.0, 5);
        KRIGING_CHECK(rSpatial.valid);
        KRIGING_CHECK(std::abs(rSpatial.mean - stations[0].value) < 1e-6);
        KRIGING_CHECK(rSpatial.stdDev < 1e-6);

        const KrigingResult rST = lk.querySpatioTemporal(
            stations[0].latDeg, stations[0].lonDeg, 120.0, 1000, stations, 5);
        KRIGING_CHECK(rST.valid);
        KRIGING_CHECK(std::abs(rST.mean - stations[0].value) < 1e-6);
        KRIGING_CHECK(rST.stdDev < 1e-6);
    }

    // 2. Heteroscedastic calm-vs-storm modulation
    {
        std::mt19937_64 rng(777ULL);
        std::normal_distribution<double> norm(0.0, 1.0);
        std::vector<KrigingSample> calmSamples;
        std::vector<KrigingSample> stormSamples;
        for (int i = 0; i < 16; ++i) {
            const double lat = 45.5 + 0.1 * (i / 4);
            const double lon = 11.0 + 0.1 * (i % 4);
            const double z = norm(rng);
            calmSamples.push_back(
                {lat, lon, 100.0, 0.05 * z, 1000, "C" + std::to_string(i), 0.0});
            stormSamples.push_back(
                {lat, lon, 100.0, 3.5 * z, 1000, "S" + std::to_string(i), 0.0});
        }
        VariogramParams vp{};
        vp.kernel = KernelType::Matern32;
        vp.nugget = 0.5;
        vp.sill = 2.0;
        vp.rangeKm = 100.0;
        vp.timeRangeHours = 4.0;

        LocalKriging calmKrig, stormKrig;
        calmKrig.build(calmSamples, vp, ElevationPrior{false, 0.0, 0.0, false});
        stormKrig.build(stormSamples, vp, ElevationPrior{false, 0.0, 0.0, false});

        const KrigingResult rCalm = calmKrig.query(45.65, 11.15, 100.0, 16);
        const KrigingResult rStorm = stormKrig.query(45.65, 11.15, 100.0, 16);
        KRIGING_CHECK(rCalm.valid && rStorm.valid);
        KRIGING_CHECK(rStorm.stdDev > rCalm.stdDev * 1.4);

        const KrigingResult rCalmST = calmKrig.querySpatioTemporal(
            45.65, 11.15, 100.0, 1000, calmSamples, 16);
        const KrigingResult rStormST = stormKrig.querySpatioTemporal(
            45.65, 11.15, 100.0, 1000, stormSamples, 16);
        KRIGING_CHECK(rCalmST.valid && rStormST.valid);
        KRIGING_CHECK(rStormST.stdDev > rCalmST.stdDev * 1.4);
    }

    std::cout << "[PASS] Zero-nugget exactness & heteroscedastic calm-vs-storm UQ\n";
}

#undef KRIGING_CHECK

} // namespace kriging_tests

inline void runKrigingTests() {
    kriging_tests::testSphereKDTreeExactness();
    kriging_tests::testExactInterpolationAndUncertaintyMonotonicity();
    kriging_tests::testElevationLapseRateAndInversionRecovery();
    kriging_tests::testSpatioTemporalUnsyncedTimestamps();
    kriging_tests::testEmpiricalVariogramFit();
    kriging_tests::testConcurrentQueries();
    kriging_tests::testConformalAndHeteroscedasticUQ();
}
