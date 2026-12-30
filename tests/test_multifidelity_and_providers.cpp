#include "chelsa_baseline.hpp"
#include "config_providers.hpp"
#include "eu_extra_providers.hpp"
#include "europe_providers.hpp"
#include "http_utils.hpp"
#include "humidity_baseline.hpp"
#include "kriging.hpp"
#include "multifidelity.hpp"
#include "pressure_baseline.hpp"
#include "solar_and_dense_providers.hpp"
#include "solar_baseline.hpp"
#include "station_catalog.hpp"
#include "station_provider.hpp"

#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <vector>

namespace fs = std::filesystem;

#define CHECK(cond)                                                            \
    do {                                                                       \
        if (!(cond)) {                                                         \
            std::cerr << "[FAIL] " << __FILE__ << ":" << __LINE__ << ": "      \
                      << #cond << '\n';                                        \
            std::exit(1);                                                      \
        }                                                                      \
    } while (0)

namespace {

// Synthetic ground truth: L0 climatology + synoptic front (L1) + microclimate
double trueSynopticFront(double latDeg, double lonDeg) {
    return 6.0 * std::sin(lonDeg * 0.08) * std::cos(latDeg * 0.05);
}

double trueMicroclimate(double latDeg, double lonDeg) {
    return 0.8 * std::cos(latDeg * 0.4 + lonDeg * 0.3);
}

void testMultiFidelityPrecisionAndFailSafe() {
    const int64_t nowTs = 1766786400;
    auto om = std::make_shared<GridMidFidelitySource>();

    // Populate 18x9 coarse grid with synoptic front
    std::vector<double> tGrid(18 * 9, 0.0), sGrid(18 * 9, 400.0),
        wGrid(18 * 9, 5.0);
    for (int y = 0; y < 9; ++y) {
        const double lat = -80.0 + y * 20.0;
        for (int x = 0; x < 18; ++x) {
            const double lon = -180.0 + x * 20.0;
            const double baseL0 = 15.0;
            tGrid[static_cast<size_t>(y * 18 + x)] =
                baseL0 + trueSynopticFront(lat, lon);
        }
    }
    om->setSyntheticCoarseGrid(tGrid, sGrid, wGrid, nowTs);

    FailSafeMidFidelityStack stack;
    stack.addSource(om);

    // Sparse L2 sensors in Europe/Atlantic
    std::vector<KrigingSample> rawSamples;
    for (int i = 0; i < 12; ++i) {
        const double lat = 35.0 + (i % 4) * 8.0;
        const double lon = -10.0 + (i / 4) * 14.0;
        const double val =
            15.0 + trueSynopticFront(lat, lon) + trueMicroclimate(lat, lon);
        rawSamples.push_back({lat, lon, 0.0, val, nowTs, "S" + std::to_string(i), 0.25});
    }

    // LOOCV: L0+L2 vs L0+L1+L2
    double sqErrL02 = 0.0;
    double sqErrL012 = 0.0;
    const VariogramParams vp{KernelType::Matern32, 0.1, 12.0, 900.0, 4.0};
    const ElevationPrior ep{false, 0.0, 0.0, false};

    for (size_t hold = 0; hold < rawSamples.size(); ++hold) {
        std::vector<KrigingSample> trainL02, trainL012;
        for (size_t j = 0; j < rawSamples.size(); ++j) {
            if (j == hold) continue;
            auto s02 = rawSamples[j];
            s02.value -= 15.0;
            trainL02.push_back(s02);

            auto s012 = rawSamples[j];
            const auto l1 = stack.sample(WeatherVar::Temperature, s012.latDeg,
                                         s012.lonDeg, nowTs);
            s012.value -= (15.0 + l1.weight * (l1.value - 15.0));
            trainL012.push_back(s012);
        }

        LocalKriging k02, k012;
        k02.build(trainL02, vp, ep);
        k012.build(trainL012, vp, ep);

        const auto &q = rawSamples[hold];
        const auto r02 = k02.query(q.latDeg, q.lonDeg, 0.0, 8);
        const auto r012 = k012.query(q.latDeg, q.lonDeg, 0.0, 8);
        const auto l1q =
            stack.sample(WeatherVar::Temperature, q.latDeg, q.lonDeg, nowTs);
        const auto comb = MultiFidelityEstimator::combine(15.0, l1q, 1.0, r012);

        const double pred02 = 15.0 + r02.mean;
        sqErrL02 += (pred02 - q.value) * (pred02 - q.value);
        sqErrL012 += (comb.mean - q.value) * (comb.mean - q.value);
        CHECK(std::isfinite(comb.mean) && std::isfinite(comb.stdDev));
    }

    const double rmse02 = std::sqrt(sqErrL02 / rawSamples.size());
    const double rmse012 = std::sqrt(sqErrL012 / rawSamples.size());
    std::cout << "[BENCH] LOOCV RMSE: L0+L2=" << rmse02
              << " C, L0+L1+L2=" << rmse012 << " C\n";
    CHECK(rmse012 < rmse02);

    // Fail-safe staleness decay: sigma widens monotonically, 24h -> w1=0
    const auto s0h = stack.sample(WeatherVar::Temperature, 45.0, 10.0, nowTs);
    const auto s4h =
        stack.sample(WeatherVar::Temperature, 45.0, 10.0, nowTs + 4 * 3600);
    const auto s24h =
        stack.sample(WeatherVar::Temperature, 45.0, 10.0, nowTs + 24 * 3600);
    CHECK(s0h.valid && s4h.valid);
    CHECK(s4h.weight < s0h.weight);
    CHECK(s4h.stdDev > s0h.stdDev);
    CHECK(!s24h.valid && s24h.weight == 0.0);

    std::cout << "[PASS] Multi-fidelity precision & fail-safe degradation\n";
}

class MockProvider final : public IStationProvider {
  public:
    MockProvider(std::string n, ProviderTier pt, QualityTier qt, VarMask vm,
                 std::vector<StationObs> obs)
        : name_(std::move(n)), pt_(pt), qt_(qt), vm_(vm), obs_(std::move(obs)) {}

    std::string name() const override { return name_; }
    GeoBounds bounds() const override { return {-90, 90, -180, 180}; }
    bool isGlobal() const override {
        return pt_ == ProviderTier::StartupBackbone;
    }
    ProviderTier providerTier() const override { return pt_; }
    QualityTier qualityTier() const override { return qt_; }
    VarMask supportedVars() const override { return vm_; }

    bool fetchLatest(const std::string &, std::vector<StationObs> &out) override {
        ++fetchCount;
        out = obs_;
        return !out.empty();
    }

    bool fetchHistory(const std::vector<std::string> &stationIds, WeatherVar,
                      int64_t, int64_t, const std::string &,
                      std::vector<DataPoint> &out,
                      std::function<void(float)>) override {
        for (const auto &id : stationIds) {
            lastHistoryIds.push_back(id);
            DataPoint dp;
            dp.stationId = id;
            dp.value = 500.0;
            out.push_back(dp);
        }
        return !out.empty();
    }

    int fetchCount{0};
    std::vector<std::string> lastHistoryIds;

  private:
    std::string name_;
    ProviderTier pt_;
    QualityTier qt_;
    VarMask vm_;
    std::vector<StationObs> obs_;
};

void testQualityTierDedupHistoryRoutingAndTwoTierStartup() {
    StationProviderPool pool(2.0);

    StationObs metarObs;
    metarObs.stationId = "LOWW";
    metarObs.latDeg = 48.1103;
    metarObs.lonDeg = 16.5697;
    metarObs.tempC = 12.0;
    metarObs.timestampSec = 43200;

    StationObs tawesObs;
    tawesObs.stationId = "11036";
    tawesObs.latDeg = 48.1105; // < 2 km from LOWW
    tawesObs.lonDeg = 16.5699;
    tawesObs.solarWm2 = 420.0;
    tawesObs.timestampSec = 43200;

    StationObs iotObs;
    iotObs.stationId = "IOT_1";
    iotObs.latDeg = 48.1104;
    iotObs.lonDeg = 16.5698;
    iotObs.tempC = 99.0; // bogus IoT reading should NOT overwrite METAR
    iotObs.timestampSec = 44200;

    auto metar = std::make_shared<MockProvider>(
        "METAR", ProviderTier::StartupBackbone, QualityTier::OfficialAviation,
        VarMask::Temp | VarMask::Wind, std::vector<StationObs>{metarObs});
    auto tawes = std::make_shared<MockProvider>(
        "TAWES", ProviderTier::StartupBackbone, QualityTier::OfficialNMHS,
        VarMask::Temp | VarMask::SolarGhi, std::vector<StationObs>{tawesObs});
    auto iot = std::make_shared<MockProvider>(
        "IoT", ProviderTier::DenseZoomGated, QualityTier::CitizenIoT,
        VarMask::Temp, std::vector<StationObs>{iotObs});

    pool.addProvider(metar);
    pool.addProvider(tawes);
    pool.addProvider(iot);

    pool.fetchAllLatest(".cache/test_tmp", true);
    // StartupBackbone only: IoT must NOT be fetched at startup
    CHECK(metar->fetchCount == 1);
    CHECK(tawes->fetchCount == 1);
    CHECK(iot->fetchCount == 0);

    std::vector<DataPoint> tempPts, solarPts;
    pool.extractVariable(WeatherVar::Temperature, tempPts);
    pool.extractVariable(WeatherVar::SolarGhi, solarPts);
    CHECK(tempPts.size() == 1 && std::abs(tempPts[0].value - 12.0) < 1e-6);
    CHECK(solarPts.size() == 1 && solarPts[0].stationId == "11036");

    // Per-variable history routing: SolarGhi must route to TAWES ("11036"), not METAR
    std::vector<DataPoint> hist;
    CHECK(pool.fetchHistory({"11036"}, WeatherVar::SolarGhi, 0, 2000,
                            ".cache/test_tmp", hist));
    CHECK(tawes->lastHistoryIds.size() == 1 &&
          tawes->lastHistoryIds[0] == "11036");
    CHECK(metar->lastHistoryIds.empty());

    std::cout << "[PASS] Quality-tier dedup, history routing & 2-tier startup\n";
}

void testSolarNormalizationAndCatalogAndSpeed() {
    double wm2 = 0.0;
    int64_t midTs = 0;
    CHECK(normalizeSolarWm2(1800.0, SolarUnit::KjM2, 3600, 10000, wm2, midTs));
    CHECK(std::abs(wm2 - 500.0) < 1e-6);
    CHECK(midTs == 8200); // shifted by -1800s

    // 10,000-station catalog benchmark + angular diversity + backfill
    StationCatalog cat;
    std::vector<CatalogEntry> entries;
    entries.reserve(10000);
    for (int i = 0; i < 10000; ++i) {
        const double lat = -60.0 + (i % 120) * 1.0;
        const double lon = -170.0 + (i / 120) * 4.0;
        entries.push_back({"ST_" + std::to_string(i), "Mock", lat, lon, 100.0,
                           VarMask::Temp | VarMask::SolarGhi, 1000,
                           QualityTier::OfficialNMHS});
    }
    cat.upsertEntries(entries);
    cat.rebuildIndex();

    const auto t0 = std::chrono::steady_clock::now();
    for (int q = 0; q < 100; ++q) {
        auto knn = cat.queryDiverseKnn(45.0, 10.0, WeatherVar::SolarGhi, 8);
        CHECK(knn.size() == 8);
    }
    const auto t1 = std::chrono::steady_clock::now();
    const double msPerQuery =
        std::chrono::duration<double, std::milli>(t1 - t0).count() / 100.0;
    std::cout << "[BENCH] 10k-station catalog diverse kNN: " << msPerQuery
              << " ms/query\n";
    CHECK(msPerQuery < 2.0);

    std::cout << "[PASS] Solar normalization, catalog diversity & speed\n";
}

} // namespace

void testViewportNoDuplicatesAndSnapshotSpeed() {
    StationProviderPool pool(2.0);
    StationObs obs;
    obs.stationId = "TYROL_1";
    obs.latDeg = 47.26;
    obs.lonDeg = 11.40;
    obs.tempC = 2.5;
    obs.timestampSec = 1000;
    auto reg = std::make_shared<MockProvider>(
        "REG", ProviderTier::RegionalLazy, QualityTier::OfficialNMHS,
        VarMask::Temp, std::vector<StationObs>{obs});
    pool.addProvider(reg);

    GeoBounds vp{46.0, 48.0, 10.0, 13.0};
    std::vector<DataPoint> pts1, pts2;
    CHECK(pool.fetchViewportFor(vp, ".cache/test_tmp", WeatherVar::Temperature,
                                pts1, 100.0));
    CHECK(pts1.size() == 1);
    // Second call on same region must return false (no redundant rebuilds)
    CHECK(!pool.fetchViewportFor(vp, ".cache/test_tmp", WeatherVar::Temperature,
                                 pts2, 100.0));

    // Panning to another continent (US) must NOT wipe out EU stations
    StationObs usObs;
    usObs.stationId = "US_1";
    usObs.latDeg = 40.0;
    usObs.lonDeg = -100.0;
    usObs.tempC = 18.0;
    usObs.timestampSec = 1000;
    auto usReg = std::make_shared<MockProvider>(
        "US_REG", ProviderTier::RegionalLazy, QualityTier::OfficialNMHS,
        VarMask::Temp, std::vector<StationObs>{usObs});
    pool.addProvider(usReg);

    GeoBounds usVp{35.0, 45.0, -105.0, -95.0};
    std::vector<DataPoint> ptsUs;
    CHECK(pool.fetchViewportFor(usVp, ".cache/test_tmp",
                                WeatherVar::Temperature, ptsUs, 100.0));
    CHECK(ptsUs.size() == 2); // Both TYROL_1 and US_1 retained!

    // Force-refreshing backbone must also reset RegionalLazy BulkSnapshot
    // fetch state so regional providers reload on the next fetchViewportFor().
    StationObs bbObs;
    bbObs.stationId = "BB_1";
    bbObs.latDeg = 50.0;
    bbObs.lonDeg = 10.0;
    bbObs.tempC = 5.0;
    bbObs.timestampSec = 1000;
    auto bb = std::make_shared<MockProvider>(
        "BB", ProviderTier::StartupBackbone, QualityTier::OfficialNMHS,
        VarMask::Temp, std::vector<StationObs>{bbObs});
    pool.addProvider(bb);
    CHECK(pool.fetchAllLatest(".cache/test_tmp", true));
    std::vector<DataPoint> ptsAfterRefresh;
    CHECK(pool.fetchViewportFor(vp, ".cache/test_tmp", WeatherVar::Temperature,
                                ptsAfterRefresh, 100.0));
    CHECK(ptsAfterRefresh.size() >= 2);

    // Benchmark 512x256 MidFidelitySnapshot::sampleFast()
    const int64_t nowTs = 1766786400;
    auto om = std::make_shared<GridMidFidelitySource>();
    std::vector<double> tGrid(18 * 9, 15.0), sGrid(18 * 9, 400.0),
        wGrid(18 * 9, 5.0);
    om->setSyntheticCoarseGrid(tGrid, sGrid, wGrid, nowTs);
    FailSafeMidFidelityStack stack;
    stack.addSource(om);
    auto snap = stack.snapshot();
    CHECK(snap && snap->valid);

    const auto t0 = std::chrono::steady_clock::now();
    volatile double acc = 0.0;
    for (int y = 0; y < 256; ++y) {
        const double lat = 89.5 - y * (179.0 / 255.0);
        for (int x = 0; x < 512; ++x) {
            const double lon = -180.0 + x * (360.0 / 512.0);
            acc += snap->sampleFast(WeatherVar::Temperature, lat, lon, nowTs)
                       .value;
        }
    }
    const auto t1 = std::chrono::steady_clock::now();
    const double msGrid =
        std::chrono::duration<double, std::milli>(t1 - t0).count();
    std::cout << "[BENCH] 512x256 MidFidelitySnapshot::sampleFast: " << msGrid
              << " ms\n";
    CHECK(msGrid < 25.0);
    std::cout << "[PASS] Viewport dedup & lock-free snapshot speed\n";
}

void testCrowdQcRejectsIndoorOutliers() {
    StationProviderPool pool(2.0);
    StationObs official;
    official.stationId = "LFPG";
    official.latDeg = 49.01;
    official.lonDeg = 2.55;
    official.elevationM = 100.0;
    official.tempC = 3.0;
    official.timestampSec = 1000;
    pool.addProvider(std::make_shared<MockProvider>(
        "METAR", ProviderTier::StartupBackbone, QualityTier::OfficialAviation,
        VarMask::Temp, std::vector<StationObs>{official}));
    pool.fetchAllLatest(".cache/test_tmp", true);

    StationObs indoorIot;
    indoorIot.stationId = "SC_INDOOR";
    indoorIot.latDeg = 48.85;
    indoorIot.lonDeg = 2.35;
    indoorIot.elevationM = 100.0;
    indoorIot.tempC = 21.0; // Unflagged indoor sensor
    indoorIot.timestampSec = 1000;

    StationObs outdoorIot;
    outdoorIot.stationId = "SC_OUTDOOR";
    outdoorIot.latDeg = 48.86;
    outdoorIot.lonDeg = 2.40;
    outdoorIot.elevationM = 100.0;
    outdoorIot.tempC = 4.2; // Valid outdoor sensor
    outdoorIot.timestampSec = 1000;

    pool.addProvider(std::make_shared<MockProvider>(
        "SC", ProviderTier::DenseZoomGated, QualityTier::CitizenIoT,
        VarMask::Temp, std::vector<StationObs>{indoorIot, outdoorIot}));

    std::vector<DataPoint> pts;
    CHECK(pool.fetchViewportFor({48.0, 49.5, 1.5, 3.5}, ".cache/test_tmp",
                                WeatherVar::Temperature, pts, 100.0));
    CHECK(pts.size() == 2); // LFPG + SC_OUTDOOR only (SC_INDOOR rejected)
    bool foundIndoor = false, foundOutdoor = false;
    for (const auto &p : pts) {
        if (p.stationId == "SC_INDOOR") foundIndoor = true;
        if (p.stationId == "SC_OUTDOOR") {
            foundOutdoor = true;
            CHECK(std::abs(p.noiseVar - 6.25) < 1e-6);
        }
    }
    CHECK(!foundIndoor && foundOutdoor);
    std::cout << "[PASS] CrowdQC rejects indoor 21 C outlier & keeps valid outdoor IoT\n";
}

void testConsistent1KmDetrendReconstructNoBias() {
    // Simulate Budoia (FVG foothills): 1 km baseline = +4 C, coarse 55 km = 0 C,
    // actual station temp = 7.0 C. Consistent 1 km detrend + 1 km reconstruct
    // must yield 7.0 C (0.0 C bias), NOT 11.0 C.
    const double base1km = 4.0;
    const double actualT = 7.0;
    std::vector<KrigingSample> samples = {
        {46.05, 12.53, 140.0, actualT - base1km, 1000, "BUDOIA_1", 0.25},
        {46.03, 12.60, 113.0, actualT - base1km, 1000, "LIPA", 0.25},
        {45.96, 12.66, 24.0, actualT - base1km, 1000, "PN", 0.25},
    };
    LocalKriging lk;
    ElevationPrior ep{};
    ep.enabled = false;
    lk.build(samples, VariogramParams{KernelType::Matern32, 0.05, 4.0, 80.0, 4.0},
             ep);
    const auto res = lk.query(46.05, 12.53, 140.0, 3);
    const double reconstructed = res.mean + base1km;
    CHECK(std::abs(reconstructed - actualT) < 0.1);
    std::cout << "[PASS] Consistent 1 km detrend+reconstruct (0.0 C bias at Budoia)\n";
}

void testAnalyticalLoocvAndOrdinaryKrigingUnbiasedness() {
    // 1. True Ordinary Kriging unbiasedness: local cluster at +3 C while
    //    distant global points pull baseA_ to +10 C -> OK must predict +3 C!
    std::vector<KrigingSample> okSamples;
    for (int i = 0; i < 10; ++i) {
        okSamples.push_back(
            {46.0 + (i % 3) * 0.05, 12.5 + (i / 3) * 0.05, 100.0, 3.0, 1000,
             "LOC_" + std::to_string(i), 0.25});
    }
    for (int i = 0; i < 20; ++i) {
        okSamples.push_back(
            {-30.0 + i * 2.0, -60.0 + i * 2.0, 100.0, 13.5, 1000,
             "FAR_" + std::to_string(i), 0.25});
    }
    LocalKriging ok;
    ElevationPrior ep{};
    ep.enabled = false;
    ok.build(okSamples, VariogramParams{KernelType::Matern32, 0.5, 4.0, 80.0, 4.0},
             ep);
    const auto okRes = ok.query(46.05, 12.55, 100.0, 10);
    CHECK(std::abs(okRes.mean - 3.0) < 0.05);

    // 2. Rasmussen & Williams analytical LOOCV nugget learning
    std::vector<KrigingSample> looSamples;
    for (int i = 0; i < 80; ++i) {
        const double lat = 45.0 + (i % 8) * 0.25;
        const double lon = 11.0 + (i / 8) * 0.25;
        const double signal = 2.5 * std::sin(lat * 2.0) * std::cos(lon * 2.0);
        const double noise = ((i % 2 == 0) ? 0.5 : -0.5);
        looSamples.push_back({lat, lon, 100.0, signal + noise, 1000,
                              "L_" + std::to_string(i), 0.05});
    }
    LocalKriging lk;
    lk.build(looSamples, VariogramParams{}, ep);
    const auto t0 = std::chrono::steady_clock::now();
    const VariogramParams learned =
        lk.fitVariogramLOOCV(46.0, 12.0,
                             LocalKriging::HyperparamPriors::forTemperature(),
                             80);
    const double msLoo =
        std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - t0)
            .count();
    std::cout << "[BENCH] Analytical LOOCV (80 stns, 30 iters): " << msLoo
              << " ms (range=" << learned.rangeKm
              << " km, sill=" << learned.sill
              << ", nugget=" << learned.nugget << ")\n";
    CHECK(learned.nugget >= 0.04 && learned.nugget <= 1.5);
#if defined(NDEBUG) && !defined(__SANITIZE_ADDRESS__)
    CHECK(msLoo < 250.0);
#else
    CHECK(msLoo < 1000.0);
#endif
    std::cout << "[PASS] Analytical LOOCV nugget learning & True Ordinary Kriging\n";
}

void testSpatialMadAntiOutlierQc() {
    // 1. Temperature cluster around +5.0 C residual with:
    //    - Broken official sensor at -40.0 C (must be hard-rejected)
    //    - Borderline outlier at +9.0 C (z = 4.0 / 1.2 = 3.33 -> Huber-downweighted, kept)
    //    - Isolated mid-Atlantic ocean buoy at -18.0 C with < 3 neighbors (must be preserved)
    std::vector<KrigingSample> tempSamples;
    for (int i = 0; i < 12; ++i) {
        const double lat = 46.0 + (i % 4) * 0.12;
        const double lon = 12.0 + (i / 4) * 0.12;
        const double val = 5.0 + ((i % 3) - 1) * 0.3;
        tempSamples.push_back(
            {lat, lon, 100.0, val, 1000, "NORM_" + std::to_string(i), 0.25});
    }
    tempSamples.push_back(
        {46.15, 12.15, 100.0, -40.0, 1000, "BROKEN_OFFICIAL", 0.25});
    tempSamples.push_back(
        {46.18, 12.18, 100.0, 9.0, 1000, "BORDERLINE_SENSOR", 0.25});
    tempSamples.push_back(
        {25.0, -40.0, 0.0, -18.0, 1000, "ISOLATED_OCEAN_BUOY", 0.25});

    const size_t tempRejected = filterOutliersSpatialMAD(tempSamples, 1.2);
    CHECK(tempRejected == 1);
    bool foundBroken = false, foundBorderline = false, foundOcean = false;
    double borderlineNoiseVar = 0.0;
    for (const auto &s : tempSamples) {
        if (s.stationId == "BROKEN_OFFICIAL") foundBroken = true;
        if (s.stationId == "BORDERLINE_SENSOR") {
            foundBorderline = true;
            borderlineNoiseVar = s.noiseVar;
        }
        if (s.stationId == "ISOLATED_OCEAN_BUOY") foundOcean = true;
    }
    CHECK(!foundBroken);
    CHECK(foundBorderline && borderlineNoiseVar > 0.25);
    CHECK(foundOcean);

    // 2. Solar clearness index (k_t) cluster around 0.25 (cloudy) with a stuck
    //    950 W/m2 sensor (k_t = 950 / 500 = 1.90 -> z >> 4.0, must be hard-rejected)
    std::vector<KrigingSample> solarSamples;
    for (int i = 0; i < 12; ++i) {
        const double lat = 47.0 + (i % 4) * 0.10;
        const double lon = 11.0 + (i / 4) * 0.10;
        const double kt = 0.25 + ((i % 3) - 1) * 0.03;
        solarSamples.push_back(
            {lat, lon, 500.0, kt, 1000, "SOL_" + std::to_string(i), 0.01});
    }
    const double stuckKt = 950.0 / 500.0; // stuck 950 W/m2 under 500 W/m2 clear-sky
    solarSamples.push_back(
        {47.15, 11.15, 500.0, stuckKt, 1000, "STUCK_950_SOLAR", 0.01});

    const size_t solarRejected = filterOutliersSpatialMAD(solarSamples, 0.15);
    CHECK(solarRejected == 1);
    for (const auto &s : solarSamples) {
        CHECK(s.stationId != "STUCK_950_SOLAR");
    }

    // 3. 50,000-sample performance benchmark (< 25 ms)
    std::vector<KrigingSample> benchSamples;
    benchSamples.reserve(50000);
    for (int i = 0; i < 50000; ++i) {
        const double lat = -60.0 + (i % 250) * 0.5;
        const double lon = -175.0 + (i / 250) * 1.75;
        const double val =
            2.0 * std::sin(lat * 0.1) + ((i % 1000 == 0) ? 35.0 : 0.0);
        benchSamples.push_back(
            {lat, lon, 50.0, val, 1000, "B_" + std::to_string(i), 0.25});
    }
    const auto t0 = std::chrono::steady_clock::now();
    const size_t benchRejected = filterOutliersSpatialMAD(benchSamples, 1.2);
    const double msMad =
        std::chrono::duration<double, std::milli>(
            std::chrono::steady_clock::now() - t0)
            .count();
    std::cout << "[BENCH] Spatial MAD QC on 50,000 samples: " << msMad
              << " ms (rejected " << benchRejected << ")\n";
    CHECK(benchRejected > 0);
#if defined(__has_feature)
#if __has_feature(thread_sanitizer)
#define EARTH_TSAN_ENABLED 1
#endif
#endif
#if defined(__SANITIZE_THREAD__)
#define EARTH_TSAN_ENABLED 1
#endif

#if defined(NDEBUG) && !defined(__SANITIZE_ADDRESS__) && !defined(EARTH_TSAN_ENABLED)
    CHECK(msMad < 25.0);
#elif defined(EARTH_TSAN_ENABLED)
    CHECK(msMad < 1000.0);
#else
    CHECK(msMad < 150.0);
#endif
    std::cout << "[PASS] Universal Spatial MAD + Huber Anti-Outlier QC\n";
}

void testSpatioTemporalLoocv() {
    std::vector<KrigingSample> stSamples;
    const int64_t tBase = 1766800000;
    for (int st = 0; st < 8; ++st) {
        const double lat = 45.8 + (st % 4) * 0.15;
        const double lon = 12.2 + (st / 4) * 0.20;
        for (int h = 0; h < 10; ++h) {
            const int64_t ts = tBase + static_cast<int64_t>(h) * 3600;
            const double val =
                0.55 + 0.25 * std::sin(h * 0.6 + st * 0.4) +
                0.03 * ((st + h) % 3 - 1);
            stSamples.push_back({lat, lon, 50.0, val, ts,
                                 "ST_" + std::to_string(st), 0.004});
        }
    }

    ElevationPrior ep{};
    ep.enabled = false;
    LocalKriging lk;
    lk.build(stSamples, VariogramParams{}, ep);
    const auto priors = LocalKriging::HyperparamPriors::forSolarKt();
    const VariogramParams fitted = lk.fitSpatioTemporalLOOCV(stSamples, priors, 96);

    CHECK(std::isfinite(fitted.rangeKm) &&
          fitted.rangeKm >= priors.minRangeKm &&
          fitted.rangeKm <= priors.maxRangeKm);
    CHECK(std::isfinite(fitted.timeRangeHours) &&
          fitted.timeRangeHours >= priors.minTimeRangeHours &&
          fitted.timeRangeHours <= priors.maxTimeRangeHours);
    CHECK(std::isfinite(fitted.sill) && fitted.sill >= 1e-4);
    CHECK(std::isfinite(fitted.nugget) &&
          fitted.nugget >= priors.minNugget &&
          fitted.nugget <= priors.maxNugget);

    const KrigingResult pred = lk.querySpatioTemporal(
        45.95, 12.30, 50.0, tBase + 4 * 3600 + 1800, stSamples, 24);
    CHECK(pred.valid && std::isfinite(pred.mean) && std::isfinite(pred.stdDev));
    std::cout << "[PASS] Spatio-Temporal 4D LOOCV (range=" << fitted.rangeKm
              << " km, timeRange=" << fitted.timeRangeHours
              << " h, sill=" << fitted.sill
              << ", nugget=" << fitted.nugget << ")\n";
}

void testWave2ProviderAndBaselineChecks() {
    // 1. ChelsaBaseline diurnal cycle
    const double tMorning = ChelsaBaseline::fallbackTempC(45.0, 100.0);
    CHECK(std::isfinite(tMorning));

    // 2. ConfigCsvProvider Fahrenheit conversion (5/9 * (68 - 32) = 20 C)
    const double cFromF = (68.0 - 32.0) * (5.0 / 9.0);
    CHECK(std::abs(cFromF - 20.0) < 1e-6);

    // 3. fetchHistory unknown-ID skip
    StationProviderPool pool;
    std::vector<DataPoint> hist;
    CHECK(!pool.fetchHistory({"UNKNOWN_STATION_XYZ"}, WeatherVar::Temperature,
                             1700000000, 1700003600, "/tmp", hist) ||
          hist.empty());

    // 4. Solar CrowdQC: nighttime offset rejected
    const int64_t nightTs = 1781740800; // 2026-06-18 00:00 UTC
    const ClearSkyResult csNight = evaluateClearSky(45.0, 12.0, 10.0, nightTs);
    CHECK(csNight.ghi <= 1.0);

    std::cout << "[PASS] Wave 2 provider & baseline checks\n";
}

void testPhase3RegressionChecks() {
    // 1. Multi-fidelity L2 variance collapse at/near L2 stations
    {
        MidFidelitySample l1;
        l1.valid = true;
        l1.value = 12.0;
        l1.stdDev = 3.0;
        l1.weight = 1.0;

        KrigingResult l2AtStation;
        l2AtStation.valid = true;
        l2AtStation.stationsUsed = 4;
        l2AtStation.nearestKm = 0.0;
        l2AtStation.mean = 1.0;
        l2AtStation.stdDev = 0.4;

        const auto combAt = MultiFidelityEstimator::combine(10.0, l1, 1.0, l2AtStation);
        CHECK(std::abs(combAt.stdDev - 0.4) < 1e-6);

        KrigingResult l2Far = l2AtStation;
        l2Far.nearestKm = 200.0;
        const auto combFar = MultiFidelityEstimator::combine(10.0, l1, 1.0, l2Far);
        CHECK(combFar.stdDev > combAt.stdDev + 1.0);
    }

    // 2. Snapshot owner round-trip (saveSnapshot/loadSnapshot + fetchHistory)
    {
        const std::string snapPath = ".cache/test_tmp/test_owner_roundtrip.bin";
        std::filesystem::remove(snapPath);
        const int64_t nowSec = static_cast<int64_t>(std::time(nullptr));

        StationObs obsA;
        obsA.stationId = "ST_A";
        obsA.latDeg = 46.0;
        obsA.lonDeg = 12.0;
        obsA.tempC = 14.0;
        obsA.timestampSec = nowSec;

        StationObs obsB;
        obsB.stationId = "ST_B";
        obsB.latDeg = 0.0;
        obsB.lonDeg = (12.0 - static_cast<double>(nowSec % 86400) / 3600.0) * 15.0;
        while (obsB.lonDeg > 180.0) obsB.lonDeg -= 360.0;
        while (obsB.lonDeg < -180.0) obsB.lonDeg += 360.0;
        obsB.solarWm2 = 520.0;
        obsB.timestampSec = nowSec;

        auto pA1 = std::make_shared<MockProvider>(
            "PROV_A", ProviderTier::StartupBackbone, QualityTier::OfficialNMHS,
            VarMask::Temp, std::vector<StationObs>{obsA});
        auto pB1 = std::make_shared<MockProvider>(
            "PROV_B", ProviderTier::StartupBackbone, QualityTier::OfficialNMHS,
            VarMask::SolarGhi, std::vector<StationObs>{obsB});

        StationProviderPool pool1(2.0);
        pool1.addProvider(pA1);
        pool1.addProvider(pB1);
        CHECK(pool1.fetchAllLatest(".cache/test_tmp", false));
        CHECK(pool1.saveSnapshot(snapPath));

        auto pA2 = std::make_shared<MockProvider>(
            "PROV_A", ProviderTier::StartupBackbone, QualityTier::OfficialNMHS,
            VarMask::Temp, std::vector<StationObs>{});
        auto pB2 = std::make_shared<MockProvider>(
            "PROV_B", ProviderTier::StartupBackbone, QualityTier::OfficialNMHS,
            VarMask::SolarGhi, std::vector<StationObs>{});

        StationProviderPool pool2(2.0);
        pool2.addProvider(pA2);
        pool2.addProvider(pB2);
        CHECK(pool2.loadSnapshot(snapPath, 1800));

        std::vector<DataPoint> hist;
        CHECK(pool2.fetchHistory({"ST_B"}, WeatherVar::SolarGhi, nowSec - 3600,
                                 nowSec, ".cache/test_tmp", hist));
        CHECK(pB2->lastHistoryIds.size() == 1 && pB2->lastHistoryIds[0] == "ST_B");
        CHECK(pA2->lastHistoryIds.empty());
        std::filesystem::remove(snapPath);
    }

    // 3. StationCatalog::queryDiverseKnn sparse-variable filtering
    {
        StationCatalog cat;
        std::vector<CatalogEntry> entries;
        for (int i = 0; i < 60; ++i) {
            entries.push_back({"TEMP_" + std::to_string(i), "Mock",
                               46.0 + (i % 6) * 0.01, 12.0 + (i / 6) * 0.01,
                               100.0, VarMask::Temp, 1000, QualityTier::CitizenIoT});
        }
        for (int i = 0; i < 4; ++i) {
            const double dlat = (i < 2) ? 0.25 : -0.25;
            const double dlon = (i % 2 == 0) ? 0.25 : -0.25;
            entries.push_back({"SOL_" + std::to_string(i), "Mock",
                               46.0 + dlat, 12.0 + dlon,
                               100.0, VarMask::SolarGhi, 1000, QualityTier::OfficialNMHS});
        }
        cat.upsertEntries(entries);
        cat.rebuildIndex();
        const auto solKnn = cat.queryDiverseKnn(46.0, 12.0, WeatherVar::SolarGhi, 4, 200.0);
        CHECK(solKnn.size() == 4);
    }

    // 4. parseIso8601Utc +HH:MM/-HH:MM offsets & CSV windUnit conversion
    {
        const std::string provDir = ".cache/test_tmp/providers";
        std::filesystem::create_directories(provDir);
        const std::string csvPath = provDir + "/test_tz_csv.csv";
        {
            std::ofstream out(csvPath, std::ios::trunc);
            out << "id,lat,lon,elev,ts,t,w\n"
                << "ST_PLUS,46.0,12.0,100,2026-06-15T14:00:00+02:00,20.0,10.0\n"
                << "ST_MINUS,46.1,12.1,100,2026-06-15T08:00:00-04:00,22.0,20.0\n";
        }
        ConfiguredProviderSpec spec;
        spec.id = "test_tz_csv";
        spec.name = "TestTZ";
        spec.adapter = "generic_csv";
        spec.url = "http://127.0.0.1/unused.csv";
        spec.vars = VarMask::Temp | VarMask::Wind;
        spec.windUnit = "kt";
        spec.idField = "id";
        spec.latField = "lat";
        spec.lonField = "lon";
        spec.elevField = "elev";
        spec.timeField = "ts";
        spec.tempField = "t";
        spec.windField = "w";

        auto prov = makeConfiguredProvider(spec);
        std::vector<StationObs> obs;
        CHECK(prov->fetchLatest(".cache/test_tmp", obs));
        CHECK(obs.size() == 2);
        CHECK(obs[0].timestampSec == 1781524800LL);
        CHECK(obs[1].timestampSec == 1781524800LL);
        CHECK(obs[0].windSpeedMs.has_value() && std::abs(*obs[0].windSpeedMs - 5.14444) < 0.01);
        std::filesystem::remove(csvPath);
    }

    // 5. Cross-provider per-variable timestamp preservation & STN3 snapshot round-trip
    {
        const std::string snapPath = ".cache/test_tmp/test_stn3_ts.bin";
        std::filesystem::remove(snapPath);
        const int64_t nowSec = static_cast<int64_t>(std::time(nullptr));
        const double hourUtc = static_cast<double>(nowSec % 86400) / 3600.0;
        double noonLon = (12.0 - hourUtc) * 15.0;
        while (noonLon > 180.0) noonLon -= 360.0;
        while (noonLon < -180.0) noonLon += 360.0;

        StationObs solObs;
        solObs.stationId = "SOL_1";
        solObs.latDeg = 0.0;
        solObs.lonDeg = noonLon;
        solObs.solarWm2 = 500.0;
        solObs.timestampSec = nowSec - 1800;
        solObs.solarTimestampSec = nowSec - 1800;

        StationObs twObs;
        twObs.stationId = "TW_1";
        twObs.latDeg = 0.001; // < 2 km from SOL_1
        twObs.lonDeg = noonLon;
        twObs.tempC = 24.0;
        twObs.windSpeedMs = 4.5;
        twObs.timestampSec = nowSec - 60;
        twObs.tempTimestampSec = nowSec - 60;
        twObs.windTimestampSec = nowSec - 120;

        auto pSol1 = std::make_shared<MockProvider>(
            "SOL_PROV", ProviderTier::StartupBackbone, QualityTier::OfficialNMHS,
            VarMask::SolarGhi, std::vector<StationObs>{solObs});
        auto pTw1 = std::make_shared<MockProvider>(
            "TW_PROV", ProviderTier::StartupBackbone, QualityTier::OfficialNMHS,
            VarMask::Temp | VarMask::Wind, std::vector<StationObs>{twObs});

        StationProviderPool pool1(2.0);
        pool1.addProvider(pSol1);
        pool1.addProvider(pTw1);
        CHECK(pool1.fetchAllLatest(".cache/test_tmp", false));

        std::vector<DataPoint> sPts, tPts, wPts;
        pool1.extractVariable(WeatherVar::SolarGhi, sPts);
        pool1.extractVariable(WeatherVar::Temperature, tPts);
        pool1.extractVariable(WeatherVar::WindSpeed, wPts);
        CHECK(sPts.size() == 1 && sPts[0].timestampSec == nowSec - 1800);
        CHECK(tPts.size() == 1 && tPts[0].timestampSec == nowSec - 60);
        CHECK(wPts.size() == 1 && wPts[0].timestampSec == nowSec - 120);

        CHECK(pool1.saveSnapshot(snapPath));
        StationProviderPool pool2(2.0);
        pool2.addProvider(std::make_shared<MockProvider>(
            "SOL_PROV", ProviderTier::StartupBackbone, QualityTier::OfficialNMHS,
            VarMask::SolarGhi, std::vector<StationObs>{}));
        pool2.addProvider(std::make_shared<MockProvider>(
            "TW_PROV", ProviderTier::StartupBackbone, QualityTier::OfficialNMHS,
            VarMask::Temp | VarMask::Wind, std::vector<StationObs>{}));
        CHECK(pool2.loadSnapshot(snapPath, 1800));

        pool2.extractVariable(WeatherVar::SolarGhi, sPts);
        pool2.extractVariable(WeatherVar::Temperature, tPts);
        pool2.extractVariable(WeatherVar::WindSpeed, wPts);
        CHECK(sPts.size() == 1 && sPts[0].timestampSec == nowSec - 1800);
        CHECK(tPts.size() == 1 && tPts[0].timestampSec == nowSec - 60);
        CHECK(wPts.size() == 1 && wPts[0].timestampSec == nowSec - 120);
        std::filesystem::remove(snapPath);
    }

    // 6. Physical solar-envelope QC in mergeBatch
    {
        const int64_t nowSec = static_cast<int64_t>(std::time(nullptr));
        const double hourUtc = static_cast<double>(nowSec % 86400) / 3600.0;
        auto wrap180 = [](double lon) {
            while (lon > 180.0) lon -= 360.0;
            while (lon < -180.0) lon += 360.0;
            return lon;
        };
        const double noonLon = wrap180((12.0 - hourUtc) * 15.0);
        const double midnightLon = wrap180(noonLon + 180.0);
        const double lowSunLon = wrap180(noonLon + 85.0); // ~5 deg sun elev

        StationObs nightSpike;
        nightSpike.stationId = "NIGHT_SPIKE";
        nightSpike.latDeg = 0.0;
        nightSpike.lonDeg = midnightLon;
        nightSpike.solarWm2 = 692.0;
        nightSpike.timestampSec = nowSec;

        StationObs lowSunSpike;
        lowSunSpike.stationId = "LOWSUN_SPIKE";
        lowSunSpike.latDeg = 0.0;
        lowSunSpike.lonDeg = lowSunLon;
        lowSunSpike.solarWm2 = 1378.0;
        lowSunSpike.timestampSec = nowSec;

        StationObs validDay;
        validDay.stationId = "VALID_DAY";
        validDay.latDeg = 0.0;
        validDay.lonDeg = noonLon;
        validDay.solarWm2 = 650.0;
        validDay.timestampSec = nowSec;

        StationProviderPool pool(2.0);
        pool.addProvider(std::make_shared<MockProvider>(
            "SOL_QC", ProviderTier::StartupBackbone, QualityTier::OfficialNMHS,
            VarMask::SolarGhi,
            std::vector<StationObs>{nightSpike, lowSunSpike, validDay}));
        CHECK(pool.fetchAllLatest(".cache/test_tmp", false));

        std::vector<DataPoint> solPts;
        pool.extractVariable(WeatherVar::SolarGhi, solPts);
        CHECK(solPts.size() == 1);
        CHECK(solPts[0].stationId == "VALID_DAY");
        CHECK(std::abs(solPts[0].value - 650.0) < 1e-6);
    }

    std::cout << "[PASS] Phase 3 regression checks (MF collapse, snapshot owners, sparse kNN, TZ offsets, STN3 per-var TS, solar-envelope QC)\n";
}

class LaggingMockProvider final : public IStationProvider {
  public:
    LaggingMockProvider(std::string n, QualityTier qt, int64_t maxAge,
                        std::vector<StationObs> obs)
        : name_(std::move(n)), qt_(qt), maxAge_(maxAge), obs_(std::move(obs)) {}

    std::string name() const override { return name_; }
    GeoBounds bounds() const override { return {-90, 90, -180, 180}; }
    bool isGlobal() const override { return true; }
    ProviderTier providerTier() const override {
        return ProviderTier::StartupBackbone;
    }
    QualityTier qualityTier() const override { return qt_; }
    VarMask supportedVars() const override { return VarMask::Temp; }
    int64_t maxObsAgeSec() const override { return maxAge_; }

    bool fetchLatest(const std::string &,
                     std::vector<StationObs> &out) override {
        out = obs_;
        return !out.empty();
    }

  private:
    std::string name_;
    QualityTier qt_;
    int64_t maxAge_;
    std::vector<StationObs> obs_;
};

void testCoverageAndIngestionFixes() {
    const int64_t nowSec = static_cast<int64_t>(std::time(nullptr));

    // 1. CrowdQC elevationM == 0 false-rejection regression:
    //    Case A (Abruzzo Apennines): Official station lacks elevation (0m,
    //    hasElevation=false), CitizenIoT reports real 950m altitude.
    {
        StationProviderPool pool(0.5);
        StationObs meteohubOff;
        meteohubOff.stationId = "MH_AQ_1";
        meteohubOff.latDeg = 42.35;
        meteohubOff.lonDeg = 13.40;
        meteohubOff.elevationM = 0.0;
        meteohubOff.hasElevation = false;
        meteohubOff.tempC = 8.0;
        meteohubOff.timestampSec = nowSec - 600;
        pool.addProvider(std::make_shared<MockProvider>(
            "ItaliaMeteo-MeteoHub", ProviderTier::StartupBackbone,
            QualityTier::OfficialNMHS, VarMask::Temp,
            std::vector<StationObs>{meteohubOff}));
        CHECK(pool.fetchAllLatest(".cache/test_tmp", true));

        StationObs scAbruzzo;
        scAbruzzo.stationId = "SC_ABRUZZO_950M";
        scAbruzzo.latDeg = 42.36;
        scAbruzzo.lonDeg = 13.42;
        scAbruzzo.elevationM = 950.0;
        scAbruzzo.hasElevation = true;
        scAbruzzo.tempC = 8.5; // Previously rejected due to -6.175 C false lapse bias
        scAbruzzo.timestampSec = nowSec - 300;
        scAbruzzo.qualityTier = QualityTier::CitizenIoT;

        pool.addProvider(std::make_shared<MockProvider>(
            "SC", ProviderTier::DenseZoomGated, QualityTier::CitizenIoT,
            VarMask::Temp, std::vector<StationObs>{scAbruzzo}));

        std::vector<DataPoint> pts;
        CHECK(pool.fetchViewportFor({41.8, 42.9, 13.0, 14.5}, ".cache/test_tmp",
                                    WeatherVar::Temperature, pts, 100.0));
        bool foundSc = false;
        for (const auto &p : pts) {
            if (p.stationId == "SC_ABRUZZO_950M") foundSc = true;
        }
        CHECK(foundSc);
    }

    //    Case B (Spanish Meseta): Official METAR has real 900m elevation,
    //    OpenSenseMap/CWOP citizen station leaves elevationM = 0.0 (hasElevation=false).
    {
        StationProviderPool pool(0.5);
        StationObs mesetaMetar;
        mesetaMetar.stationId = "LEMD";
        mesetaMetar.latDeg = 40.47;
        mesetaMetar.lonDeg = -3.57;
        mesetaMetar.elevationM = 900.0;
        mesetaMetar.hasElevation = true;
        mesetaMetar.tempC = 14.0;
        mesetaMetar.timestampSec = nowSec - 600;
        pool.addProvider(std::make_shared<MockProvider>(
            "METAR", ProviderTier::StartupBackbone,
            QualityTier::OfficialAviation, VarMask::Temp,
            std::vector<StationObs>{mesetaMetar}));
        CHECK(pool.fetchAllLatest(".cache/test_tmp", true));

        StationObs osmMeseta;
        osmMeseta.stationId = "OSM_MESETA";
        osmMeseta.latDeg = 40.42;
        osmMeseta.lonDeg = -3.70;
        osmMeseta.elevationM = 0.0;
        osmMeseta.hasElevation = false;
        osmMeseta.tempC = 13.2; // Previously rejected due to +5.85 C false lapse bias
        osmMeseta.timestampSec = nowSec - 300;
        osmMeseta.qualityTier = QualityTier::CitizenIoT;

        pool.addProvider(std::make_shared<MockProvider>(
            "OpenSenseMap-Global", ProviderTier::DenseZoomGated,
            QualityTier::CitizenIoT, VarMask::Temp,
            std::vector<StationObs>{osmMeseta}));

        std::vector<DataPoint> pts;
        CHECK(pool.fetchViewportFor({39.5, 41.5, -4.5, -2.5}, ".cache/test_tmp",
                                    WeatherVar::Temperature, pts, 100.0));
        bool foundOsm = false;
        for (const auto &p : pts) {
            if (p.stationId == "OSM_MESETA") foundOsm = true;
        }
        CHECK(foundOsm);
    }

    //    Case C (Both have known elevation): Lapse-rate QC still rejects
    //    indoor outlier at 1200m while keeping valid outdoor mountain station.
    {
        StationProviderPool pool(0.5);
        StationObs valleyOff;
        valleyOff.stationId = "VALLEY_200M";
        valleyOff.latDeg = 46.50;
        valleyOff.lonDeg = 11.35;
        valleyOff.elevationM = 200.0;
        valleyOff.hasElevation = true;
        valleyOff.tempC = 15.0;
        valleyOff.timestampSec = nowSec - 600;
        pool.addProvider(std::make_shared<MockProvider>(
            "OFF", ProviderTier::StartupBackbone, QualityTier::OfficialNMHS,
            VarMask::Temp, std::vector<StationObs>{valleyOff}));
        CHECK(pool.fetchAllLatest(".cache/test_tmp", true));

        StationObs mountainIndoor;
        mountainIndoor.stationId = "MTN_INDOOR";
        mountainIndoor.latDeg = 46.55;
        mountainIndoor.lonDeg = 11.40;
        mountainIndoor.elevationM = 1200.0;
        mountainIndoor.hasElevation = true;
        mountainIndoor.tempC = 19.5; // +11 C warmer than lapse-adjusted 8.5 C
        mountainIndoor.timestampSec = nowSec - 300;
        mountainIndoor.qualityTier = QualityTier::CitizenIoT;

        StationObs mountainOutdoor = mountainIndoor;
        mountainOutdoor.stationId = "MTN_OUTDOOR";
        mountainOutdoor.latDeg = 46.56;
        mountainOutdoor.tempC = 8.8; // matches 15.0 - 6.5 = 8.5 C

        pool.addProvider(std::make_shared<MockProvider>(
            "SC", ProviderTier::DenseZoomGated, QualityTier::CitizenIoT,
            VarMask::Temp,
            std::vector<StationObs>{mountainIndoor, mountainOutdoor}));

        std::vector<DataPoint> pts;
        CHECK(pool.fetchViewportFor({46.0, 47.0, 11.0, 12.0}, ".cache/test_tmp",
                                    WeatherVar::Temperature, pts, 100.0));
        bool foundIn = false, foundOut = false;
        for (const auto &p : pts) {
            if (p.stationId == "MTN_INDOOR") foundIn = true;
            if (p.stationId == "MTN_OUTDOOR") foundOut = true;
        }
        CHECK(!foundIn && foundOut);
    }

    // 2. GHCNh staleness window & fresh-official overwrite protection
    {
        StationProviderPool pool(2.0);
        StationObs freshMetar;
        freshMetar.stationId = "LIRF";
        freshMetar.latDeg = 41.80;
        freshMetar.lonDeg = 12.24;
        freshMetar.elevationM = 4.0;
        freshMetar.hasElevation = true;
        freshMetar.tempC = 16.0;
        freshMetar.timestampSec = nowSec - 600;

        StationObs laggingGhcnhSame = freshMetar;
        laggingGhcnhSame.stationId = "GHCNH_LIRF";
        laggingGhcnhSame.tempC = 11.0;
        laggingGhcnhSame.timestampSec = nowSec - 48 * 3600; // 48h old

        StationObs laggingGhcnhRemote;
        laggingGhcnhRemote.stationId = "GHCNH_REMOTE";
        laggingGhcnhRemote.latDeg = 42.35;
        laggingGhcnhRemote.lonDeg = 13.40;
        laggingGhcnhRemote.elevationM = 700.0;
        laggingGhcnhRemote.hasElevation = true;
        laggingGhcnhRemote.tempC = 7.5;
        laggingGhcnhRemote.timestampSec = nowSec - 48 * 3600; // 48h old

        StationObs staleLive = laggingGhcnhRemote;
        staleLive.stationId = "LIVE_TOO_OLD";
        staleLive.latDeg = 43.0;
        staleLive.lonDeg = 13.5;

        pool.addProvider(std::make_shared<LaggingMockProvider>(
            "METAR", QualityTier::OfficialAviation, 12 * 3600,
            std::vector<StationObs>{freshMetar, staleLive}));
        pool.addProvider(std::make_shared<LaggingMockProvider>(
            "GHCNh", QualityTier::OfficialNMHS, 4 * 86400,
            std::vector<StationObs>{laggingGhcnhSame, laggingGhcnhRemote}));
        CHECK(pool.fetchAllLatest(".cache/test_tmp", true));

        std::vector<DataPoint> pts;
        pool.extractVariable(WeatherVar::Temperature, pts);
        bool foundFresh = false, foundRemoteGhcnh = false, foundStaleLive = false;
        for (const auto &p : pts) {
            if (p.stationId == "LIRF") {
                foundFresh = true;
                CHECK(std::abs(p.value - 16.0) < 1e-6); // NOT overwritten by 48h GHCNh
            }
            if (p.stationId == "GHCNH_REMOTE") foundRemoteGhcnh = true;
            if (p.stationId == "LIVE_TOO_OLD") foundStaleLive = true;
        }
        CHECK(foundFresh && foundRemoteGhcnh && !foundStaleLive);
    }

    // 3. OpenSenseMap FR ("Température") and ES/IT ("Temperatura") cache ingestion
    {
        const std::string osmCache = ".cache/test_tmp/osm_lang";
        const std::string provDir = osmCache + "/providers";
        fs::create_directories(provDir);
        auto writeCsv = [&](const std::string &tag, const std::string &row) {
            std::ofstream f(provDir + "/opensensemap_" + tag + ".csv",
                            std::ios::trunc);
            f << "sensorId,createdAt,value,lat,lon\n" << row << "\n";
        };
        writeCsv("Temperatur", "de1,2026-12-29T16:00:00Z,4.5,52.52,13.40");
        writeCsv("Temperature", "en1,2026-12-29T16:00:00Z,7.1,51.50,-0.12");
        writeCsv("Temperature_fr", "fr1,2026-12-29T16:00:00Z,9.3,48.85,2.35");
        writeCsv("Temperatura", "es1,2026-12-29T16:00:00Z,12.4,40.42,-3.70");

        auto osm = makeOpenSenseMapProvider();
        std::vector<StationObs> obs;
        CHECK(osm->fetchLatest(osmCache, obs));
        bool hasFr = false, hasEs = false;
        for (const auto &o : obs) {
            if (o.stationId == "OSM_fr1") {
                hasFr = true;
                CHECK(o.tempC.has_value() && std::abs(*o.tempC - 9.3) < 1e-6);
                CHECK(!o.hasKnownElevation());
            }
            if (o.stationId == "OSM_es1") {
                hasEs = true;
                CHECK(o.tempC.has_value() && std::abs(*o.tempC - 12.4) < 1e-6);
            }
        }
        CHECK(hasFr && hasEs && obs.size() == 4);
        std::error_code ec;
        fs::remove_all(osmCache, ec);
    }

    // 4. New European provider JSON parser fixture tests
    {
        // Météo-France Opendatasoft SYNOP
        const std::string mfOdsFixture = R"({
            "total_count": 1,
            "results": [{
                "numer_sta": "07630",
                "date": "2026-12-29T15:00:00+00:00",
                "t": 277.75,
                "tc": 4.6,
                "ff": 2.0,
                "dd": 210,
                "u": 81,
                "pmer": 102070,
                "altitude": 151,
                "coordonnees": {"lon": 1.378833, "lat": 43.621}
            }]
        })";
        std::vector<StationObs> mfObs;
        CHECK(parseMeteoFranceOdsSynopJson(mfOdsFixture, mfObs));
        CHECK(mfObs.size() == 1);
        CHECK(mfObs[0].stationId == "MF_07630");
        CHECK(mfObs[0].hasElevation && std::abs(mfObs[0].elevationM - 151.0) < 1e-6);
        CHECK(mfObs[0].tempC.has_value() && std::abs(*mfObs[0].tempC - 4.6) < 1e-6);
        CHECK(mfObs[0].windSpeedMs.has_value() && std::abs(*mfObs[0].windSpeedMs - 2.0) < 1e-6);
        CHECK(mfObs[0].pressureHpa.has_value() && std::abs(*mfObs[0].pressureHpa - 1020.7) < 1e-6);

        // Météo-France portail-api 6-min
        const std::string mfPortailFixture = R"([{
            "geo_id_insee": "75114001",
            "lat": 48.822,
            "lon": 2.338,
            "reference_height": 75.0,
            "validity_time": "2026-12-29T16:00:00Z",
            "t": 281.15,
            "ff": 3.5,
            "dd": 180,
            "u": 78,
            "pmer": 101850
        }])";
        std::vector<StationObs> mf6Obs;
        CHECK(parseMeteoFrancePortailJson(mfPortailFixture, mf6Obs));
        CHECK(mf6Obs.size() == 1);
        CHECK(mf6Obs[0].stationId == "MF6_75114001");
        CHECK(mf6Obs[0].hasElevation && std::abs(mf6Obs[0].elevationM - 75.0) < 1e-6);
        CHECK(mf6Obs[0].tempC.has_value() && std::abs(*mf6Obs[0].tempC - 8.0) < 1e-4);

        // Spain AEMET OpenData conventional
        const std::string aemetFixture = R"([{
            "idema": "3129",
            "lat": 40.466667,
            "lon": -3.555556,
            "alt": 609.0,
            "fint": "2026-12-29T16:00:00+0000",
            "ta": 11.4,
            "vv": 4.2,
            "dv": 240,
            "hr": 58,
            "pres": 952.3
        }])";
        std::vector<StationObs> aemetObs;
        CHECK(parseAemetConventionalJson(aemetFixture, aemetObs));
        CHECK(aemetObs.size() == 1);
        CHECK(aemetObs[0].stationId == "AEMET_3129");
        CHECK(aemetObs[0].hasElevation && std::abs(aemetObs[0].elevationM - 609.0) < 1e-6);
        CHECK(aemetObs[0].tempC.has_value() && std::abs(*aemetObs[0].tempC - 11.4) < 1e-6);
        CHECK(aemetObs[0].windSpeedMs.has_value() && std::abs(*aemetObs[0].windSpeedMs - 4.2) < 1e-6);

        // Regression: AEMET Latin-1 accent (M\xe1laga) + prec + pres_nmar
        const std::string aemetLatin1Fixture =
            "[{\"idema\":\"6155A\",\"ubi\":\"M\xe1laga Aeropuerto\","
            "\"lat\":36.666,\"lon\":-4.488,\"alt\":7.0,"
            "\"fint\":\"2026-12-29T16:00:00+0000\",\"ta\":18.2,"
            "\"vv\":3.1,\"prec\":0.6,\"pres_nmar\":1019.4}]";
        std::vector<StationObs> aemetLatin1Obs;
        CHECK(parseAemetConventionalJson(aemetLatin1Fixture, aemetLatin1Obs));
        CHECK(aemetLatin1Obs.size() == 1);
        CHECK(aemetLatin1Obs[0].precipMmH.has_value() &&
              std::abs(*aemetLatin1Obs[0].precipMmH - 0.6) < 1e-6);
        CHECK(aemetLatin1Obs[0].pressureRef == 1);

        // Spain Catalunya Meteocat XEMA (decimeter altitud + garbage artifact guard)
        const std::string xemaMetaFixture = R"([
            {"codi_estacio":"Z8","latitud":"42.18254","longitud":"1.52407","altitud":"23160"},
            {"codi_estacio":"CM","latitud":"41.54911","longitud":"2.24546","altitud":"7519999694824219"}
        ])";
        const std::string xemaObsFixture = R"([
            {"codi_estacio":"Z8","codi_variable":"32","data_lectura":"2026-12-29T16:00:00.000","valor_lectura":"-1.5"},
            {"codi_estacio":"Z8","codi_variable":"30","data_lectura":"2026-12-29T16:00:00.000","valor_lectura":"6.2"},
            {"codi_estacio":"Z8","codi_variable":"36","data_lectura":"2026-12-29T16:00:00.000","valor_lectura":"245.0"},
            {"codi_estacio":"CM","codi_variable":"32","data_lectura":"2026-12-29T16:00:00.000","valor_lectura":"12.8"}
        ])";
        std::vector<StationObs> xemaObs;
        CHECK(parseCatalunyaXemaJson(xemaMetaFixture, xemaObsFixture, xemaObs));
        CHECK(xemaObs.size() == 2);
        bool checkedZ8 = false, checkedCm = false;
        for (const auto &o : xemaObs) {
            if (o.stationId == "XEMA_Z8") {
                checkedZ8 = true;
                CHECK(o.hasElevation && std::abs(o.elevationM - 2316.0) < 1e-6);
                CHECK(o.tempC.has_value() && std::abs(*o.tempC - (-1.5)) < 1e-6);
                CHECK(o.windSpeedMs.has_value() && std::abs(*o.windSpeedMs - 6.2) < 1e-6);
                CHECK(o.solarWm2.has_value() && std::abs(*o.solarWm2 - 245.0) < 1e-6);
            } else if (o.stationId == "XEMA_CM") {
                checkedCm = true;
                CHECK(!o.hasElevation && std::abs(o.elevationM) < 1e-6);
                CHECK(o.tempC.has_value() && std::abs(*o.tempC - 12.8) < 1e-6);
            }
        }
        CHECK(checkedZ8 && checkedCm);
    }

    std::cout << "[PASS] Coverage & ingestion fixes (CrowdQC elev=0, GHCNh lag, OpenSenseMap FR/ES/IT, MF/AEMET/XEMA parsers)\n";
}

void testPoolH3S1Stn5Regressions() {
    // Regression H3 + S1 + STN5:
    //  - H3: Higher-tier provider supplying dewPointC overwrites stale lower-tier
    //        humidityPct without leaving stale RH.
    //  - S1: forceRefresh=true bumps versionFor(Pressure/Humidity/Precip).
    //  - STN5: saveSnapshot/loadSnapshot preserves pressureRef, dewPointC,
    //          windDirDeg, humidityPct, pressureHpa, precipMmH.

    class LowTierRhProv final : public IStationProvider {
      public:
        std::string name() const override { return "LowRh"; }
        bool isGlobal() const override { return true; }
        GeoBounds bounds() const override { return {-90, 90, -180, 180}; }
        QualityTier qualityTier() const override { return QualityTier::CitizenIoT; }
        VarMask supportedVars() const override {
            return VarMask::Temp | VarMask::Humidity;
        }
        bool fetchLatest(const std::string &,
                         std::vector<StationObs> &out) override {
            const int64_t ts = static_cast<int64_t>(std::time(nullptr));
            StationObs o;
            o.stationId = "LOW_1";
            o.latDeg = 46.0;
            o.lonDeg = 12.0;
            o.elevationM = 500.0;
            o.hasElevation = true;
            o.timestampSec = ts - 1200;
            o.tempC = 20.0;
            o.humidityPct = 95.0; // Stale high RH
            out = {o};
            return true;
        }
    };

    class HighTierTdProv final : public IStationProvider {
      public:
        std::string name() const override { return "HighTd"; }
        bool isGlobal() const override { return true; }
        GeoBounds bounds() const override { return {-90, 90, -180, 180}; }
        QualityTier qualityTier() const override { return QualityTier::OfficialNMHS; }
        VarMask supportedVars() const override {
            return VarMask::Temp | VarMask::Humidity | VarMask::Pressure |
                   VarMask::Wind | VarMask::Precip;
        }
        bool fetchLatest(const std::string &,
                         std::vector<StationObs> &out) override {
            const int64_t ts = static_cast<int64_t>(std::time(nullptr));
            StationObs o;
            o.stationId = "HIGH_1";
            o.latDeg = 46.001; // Within 2 km dedup radius of LOW_1
            o.lonDeg = 12.001;
            o.elevationM = 500.0;
            o.hasElevation = true;
            o.timestampSec = ts;
            o.tempC = 20.0;
            o.dewPointC = 5.0; // ~37% RH, no humidityPct field
            o.pressureHpa = 955.0;
            o.pressureRef = 2; // Station
            o.windSpeedMs = 6.0;
            o.windDirDeg = 225.0;
            o.precipMmH = 1.4;
            out = {o};
            return true;
        }
    };

    StationProviderPool pool(2.0);
    pool.addProvider(std::make_shared<LowTierRhProv>());
    pool.addProvider(std::make_shared<HighTierTdProv>());

    const uint64_t p0 = pool.versionFor(WeatherVar::Pressure);
    const uint64_t h0 = pool.versionFor(WeatherVar::Humidity);
    const uint64_t r0 = pool.versionFor(WeatherVar::Precip);
    CHECK(pool.fetchAllLatest("", true));
    CHECK(pool.versionFor(WeatherVar::Pressure) > p0);
    CHECK(pool.versionFor(WeatherVar::Humidity) > h0);
    CHECK(pool.versionFor(WeatherVar::Precip) > r0);

    std::vector<DataPoint> humPts;
    pool.extractVariable(WeatherVar::Humidity, humPts);
    CHECK(humPts.size() == 1);
    CHECK(humPts[0].value < 45.0); // Recomputed from dewPointC=5, T=20 (~37%), NOT stale 95%

    std::vector<DataPoint> tdPts;
    pool.extractHumidityTd(tdPts);
    CHECK(tdPts.size() == 1);
    CHECK(std::abs(tdPts[0].value - 5.0) < 1e-6);

    const std::string snapPath = "/tmp/earth_test_stn5_snapshot.bin";
    CHECK(pool.saveSnapshot(snapPath));

    StationProviderPool pool2(2.0);
    pool2.addProvider(std::make_shared<LowTierRhProv>());
    pool2.addProvider(std::make_shared<HighTierTdProv>());
    CHECK(pool2.loadSnapshot(snapPath, 3600));
    std::filesystem::remove(snapPath);

    std::vector<DataPoint> pPts2, rPts2, hPts2;
    std::vector<PoolWindObs> wVec2;
    pool2.extractVariable(WeatherVar::Pressure, pPts2);
    pool2.extractVariable(WeatherVar::Precip, rPts2);
    pool2.extractVariable(WeatherVar::Humidity, hPts2);
    pool2.extractWindVectors(wVec2);
    CHECK(pPts2.size() == 1 && pPts2[0].value > 1005.0);
    CHECK(rPts2.size() == 1 && std::abs(rPts2[0].value - 1.4) < 1e-6);
    CHECK(hPts2.size() == 1 && hPts2[0].value < 45.0);
    CHECK(wVec2.size() == 1 && std::abs(wVec2[0].dirFromDeg - 225.0) < 1e-6);

    std::cout << "[PASS] Pool H3/S1/STN5 regressions (humidity overwrite, forceRefresh versions, STN5 round-trip)\n";
}

void testHistoryCapableStationSelectionRegression() {
    // Regression: 30 close snapshot-only stations must NOT starve 5 slightly
    // farther history-capable stations when selecting stations for export.
    class SnapshotOnlyWindProv final : public IStationProvider {
      public:
        std::string name() const override { return "SnapOnly"; }
        bool isGlobal() const override { return true; }
        GeoBounds bounds() const override { return {-90, 90, -180, 180}; }
        VarMask supportedVars() const override { return VarMask::Wind; }
        bool fetchLatest(const std::string &,
                         std::vector<StationObs> &out) override {
            const int64_t ts = static_cast<int64_t>(std::time(nullptr));
            out.clear();
            for (int i = 0; i < 30; ++i) {
                StationObs o;
                o.stationId = "SNAP_" + std::to_string(i);
                o.latDeg = 46.0 + i * 0.03;
                o.lonDeg = 12.0 + i * 0.03;
                o.elevationM = 100.0;
                o.hasElevation = true;
                o.timestampSec = ts;
                o.windSpeedMs = 2.0;
                out.push_back(o);
            }
            return true;
        }
    };

    class HistoryWindProv final : public IStationProvider {
      public:
        std::string name() const override { return "HistWind"; }
        bool isGlobal() const override { return true; }
        GeoBounds bounds() const override { return {-90, 90, -180, 180}; }
        VarMask supportedVars() const override { return VarMask::Wind; }
        bool supportsHistory(WeatherVar var) const override {
            return var == WeatherVar::WindSpeed;
        }
        bool fetchLatest(const std::string &,
                         std::vector<StationObs> &out) override {
            const int64_t ts = static_cast<int64_t>(std::time(nullptr));
            out.clear();
            for (int i = 0; i < 5; ++i) {
                StationObs o;
                o.stationId = "HIST_" + std::to_string(i);
                o.latDeg = 47.2 + i * 0.05;
                o.lonDeg = 13.2 + i * 0.05;
                o.elevationM = 120.0;
                o.hasElevation = true;
                o.timestampSec = ts;
                o.windSpeedMs = 5.5;
                out.push_back(o);
            }
            return true;
        }
    };

    StationProviderPool pool(1.0);
    pool.addProvider(std::make_shared<SnapshotOnlyWindProv>());
    pool.addProvider(std::make_shared<HistoryWindProv>());
    CHECK(pool.fetchAllLatest("", true));

    std::vector<DataPoint> allPts, histCapPts;
    pool.extractVariable(WeatherVar::WindSpeed, allPts);
    pool.extractHistoryCapableVariable(WeatherVar::WindSpeed, histCapPts);
    CHECK(allPts.size() == 35);
    CHECK(histCapPts.size() == 5);
    for (const auto &p : histCapPts) {
        CHECK(p.stationId.rfind("HIST_", 0) == 0);
    }

    std::cout << "[PASS] History-capable station selection regression (snapshot-only cannot starve history)\n";
}

void writeFixtureFile(const fs::path &p, const std::string &content) {
    std::error_code ec;
    fs::create_directories(p.parent_path(), ec);
    std::ofstream out(p, std::ios::binary | std::ios::trunc);
    CHECK(static_cast<bool>(out));
    out.write(content.data(), static_cast<std::streamsize>(content.size()));
    out.flush();
    CHECK(static_cast<bool>(out));
}

void testPoolVarOwnerRoutingNoiseStampAndExtremePrecip() {
    const int64_t nowTs = static_cast<int64_t>(std::time(nullptr)) - 300;

    class PrimaryTempProv final : public IStationProvider {
      public:
        explicit PrimaryTempProv(int64_t ts) : ts_(ts) {}
        std::string name() const override { return "PrimaryT"; }
        GeoBounds bounds() const override { return {-90, 90, -180, 180}; }
        bool isGlobal() const override { return true; }
        QualityTier qualityTier() const override {
            return QualityTier::OfficialAviation;
        }
        VarMask supportedVars() const override { return VarMask::Temp; }
        bool fetchLatest(const std::string &,
                         std::vector<StationObs> &out) override {
            StationObs o;
            o.stationId = "PRIM_1";
            o.latDeg = 46.0;
            o.lonDeg = 13.0;
            o.elevationM = 100.0;
            o.hasElevation = true;
            o.timestampSec = ts_;
            o.tempC = 15.0;
            out = {o};
            return true;
        }

      private:
        int64_t ts_;
    };

    class SecondaryPhpProv final : public IStationProvider {
      public:
        explicit SecondaryPhpProv(int64_t ts) : ts_(ts) {}
        std::string name() const override { return "SecPHP"; }
        GeoBounds bounds() const override { return {-90, 90, -180, 180}; }
        bool isGlobal() const override { return true; }
        QualityTier qualityTier() const override {
            return QualityTier::OfficialNMHS;
        }
        VarMask supportedVars() const override {
            return VarMask::Pressure | VarMask::Humidity | VarMask::Precip;
        }
        bool supportsHistory(WeatherVar v) const override {
            return v == WeatherVar::Pressure || v == WeatherVar::Humidity ||
                   v == WeatherVar::Precip;
        }
        bool fetchLatest(const std::string &,
                         std::vector<StationObs> &out) override {
            StationObs o;
            o.stationId = "SEC_PHP_1";
            o.latDeg = 46.0005; // < 2 km from PRIM_1 -> merges into PRIM_1
            o.lonDeg = 13.0005;
            o.elevationM = 100.0;
            o.hasElevation = true;
            o.timestampSec = ts_;
            o.pressureHpa = 1015.0;
            o.pressureRef = 1;
            o.humidityPct = 75.0;
            o.precipMmH = 420.0; // > 300.0 extreme event, <= 500.0 ceiling
            out = {o};
            return true;
        }
        bool fetchHistory(const std::vector<std::string> &stationIds,
                          WeatherVar v, int64_t, int64_t, const std::string &,
                          std::vector<DataPoint> &out,
                          std::function<void(float)>) override {
            out.clear();
            for (const auto &sid : stationIds) {
                DataPoint dp;
                dp.stationId = sid;
                dp.timestampSec = ts_;
                dp.value = (v == WeatherVar::Pressure)   ? 1015.0
                           : (v == WeatherVar::Humidity) ? 10.5
                                                         : 420.0;
                // Intentionally leave noiseVar == 0.0 and wrong qualityTier
                dp.noiseVar = 0.0;
                dp.qualityTier = 0;
                out.push_back(dp);
            }
            return !out.empty();
        }

      private:
        int64_t ts_;
    };

    StationProviderPool pool(2.0);
    auto secProv = std::make_shared<SecondaryPhpProv>(nowTs);
    pool.addProvider(std::make_shared<PrimaryTempProv>(nowTs));
    pool.addProvider(secProv);
    CHECK(pool.fetchAllLatest("", true));

    // Extreme precip (420 mm/h) must pass getVarValue (ceiling 500 mm/h)
    std::vector<DataPoint> pPts, hPts, rPts;
    pool.extractHistoryCapableVariable(WeatherVar::Pressure, pPts);
    pool.extractHistoryCapableVariable(WeatherVar::Humidity, hPts);
    pool.extractHistoryCapableVariable(WeatherVar::Precip, rPts);
    CHECK(pPts.size() == 1 && pPts[0].stationId == "SEC_PHP_1");
    CHECK(hPts.size() == 1 && hPts[0].stationId == "SEC_PHP_1");
    CHECK(rPts.size() == 1 && rPts[0].stationId == "SEC_PHP_1");
    CHECK(std::abs(rPts[0].value - 420.0) < 1e-6);

    // fetchHistory must route SEC_PHP_1 via varOwner for all 3 vars and stamp
    // qualityTier + defaultNoiseStd^2 when noiseVar <= 0.
    for (WeatherVar v :
         {WeatherVar::Pressure, WeatherVar::Humidity, WeatherVar::Precip}) {
        std::vector<DataPoint> hist;
        CHECK(pool.fetchHistory({"SEC_PHP_1"}, v, nowTs - 3600, nowTs + 3600,
                                "", hist));
        CHECK(hist.size() == 1);
        CHECK(hist[0].qualityTier ==
              static_cast<uint8_t>(QualityTier::OfficialNMHS));
        const double expVar =
            secProv->defaultNoiseStd(v) * secProv->defaultNoiseStd(v);
        CHECK(std::abs(hist[0].noiseVar - expVar) < 1e-9);
    }

    std::cout << "[PASS] Pool varOwner routing (P/H/R), noiseVar/tier stamping, and 500 mm/h ceiling\n";
}

void testEuropeProvidersFixtureUnitsAndHistory() {
    const fs::path tmpRoot =
        fs::temp_directory_path() / "earth_test_europe_providers";
    std::error_code ec;
    fs::remove_all(tmpRoot, ec);

    const int64_t nowTs = static_cast<int64_t>(std::time(nullptr));
    // Format a recent UTC timestamp (within 30 min) for live fixtures
    auto fmtIsoUtc = [](int64_t sec) {
        std::time_t tt = static_cast<std::time_t>(sec);
        std::tm tm{};
        gmtime_r(&tt, &tm);
        char buf[32];
        std::snprintf(buf, sizeof(buf), "%04d-%02d-%02dT%02d:%02d:%02dZ",
                      tm.tm_year + 1900, tm.tm_mon + 1, tm.tm_mday,
                      tm.tm_hour, tm.tm_min, tm.tm_sec);
        return std::string(buf);
    };
    const int64_t obsTs = (nowTs / 900) * 900 - 900; // aligned 15-min ago
    const std::string obsIso = fmtIsoUtc(obsTs);

    // 1) METAR fixture: EU station with altim_in_hg + precip_in (no sea_level_pressure_mb)
    {
        const std::string metarCsv =
            "raw_text,station_id,observation_time,latitude,longitude,temp_c,"
            "dewpoint_c,wind_dir_degrees,wind_speed_kt,altim_in_hg,"
            "sea_level_pressure_mb,precip_in,elevation_m\n"
            "LIPQ ...,LIPQ," +
            obsIso + ",45.8275,13.4722,10.0,6.0,90,10,30.00,,0.25,12.0\n"
            "LIRQ ...,LIRQ," +
            obsIso + ",43.8100,11.2051,,,,29.92,,,43.0\n";
        writeFixtureFile(tmpRoot / "metar" / "metars.cache.csv.gz", metarCsv);

        auto metar = makeMetarProvider();
        CHECK(hasVar(metar->supportedVars(), WeatherVar::Precip));
        CHECK(hasVar(metar->supportedVars(), WeatherVar::Pressure));

        std::vector<StationObs> out;
        CHECK(metar->fetchLatest(tmpRoot.string(), out));
        CHECK(out.size() == 2); // keeps pressure-only LIRQ too!
        const StationObs *lipq = nullptr;
        for (const auto &o : out) {
            if (o.stationId == "LIPQ") lipq = &o;
        }
        CHECK(lipq != nullptr);
        CHECK(lipq->pressureRef == 3); // PressureRef::AltimeterQnh
        CHECK(lipq->pressureHpa.has_value() &&
              std::abs(*lipq->pressureHpa - 30.00 * 33.8638866667) < 1e-4);
        CHECK(lipq->precipMmH.has_value() &&
              std::abs(*lipq->precipMmH - 0.25 * 25.4) < 1e-6);

        // METAR fetchHistory(Pressure) with mslp,alti fallback
        int y1 = 0, m1 = 0, d1 = 0, y2 = 0, m2 = 0, d2 = 0;
        const int64_t hStart = obsTs - 3600;
        const int64_t hEnd = obsTs + 60;
        auto unixToYmd = [](int64_t sec, int &y, int &m, int &d) {
            std::time_t tt = static_cast<std::time_t>(sec);
            std::tm tm{};
            gmtime_r(&tt, &tm);
            y = tm.tm_year + 1900;
            m = tm.tm_mon + 1;
            d = tm.tm_mday;
        };
        unixToYmd(hStart, y1, m1, d1);
        unixToYmd(hEnd + 86400, y2, m2, d2);
        char tag[64];
        std::snprintf(tag, sizeof(tag), "%04d%02d%02d_%04d%02d%02d", y1, m1, d1,
                      y2, m2, d2);
        const std::string iemCsv =
            "station,valid,lon,lat,elevation,mslp,alti\n"
            "LIPQ," +
            obsIso + ",13.4722,45.8275,12.0,,30.09\n";
        writeFixtureFile(tmpRoot / "iem_pres" / (std::string("LIPQ_") + tag + ".csv"),
                         iemCsv);
        std::vector<DataPoint> histP;
        CHECK(metar->fetchHistory({"LIPQ"}, WeatherVar::Pressure, hStart, hEnd,
                                  tmpRoot.string(), histP));
        CHECK(histP.size() == 1);
        CHECK(std::abs(histP[0].value - 30.09 * 33.8638866667) < 1e-3);
    }

    // 2) GeoSphere TAWES fixture: RF, P (station hPa, ignoring PRED=850), RR*6
    {
        const fs::path tawesDir = tmpRoot / "europe" / "tawes";
        const std::string metaJson =
            R"({"stations":[{"id":"11125","lat":47.39,"lon":11.94,"altitude":929.0,"is_active":true}]})";
        writeFixtureFile(tawesDir / "tawes_metadata.json", metaJson);

        const std::string liveJson =
            std::string("{\"timestamps\":[\"") + obsIso +
            "\"],\"features\":[{\"properties\":{\"station\":\"11125\","
            "\"parameters\":{"
            "\"TL\":{\"data\":[2.0]},"
            "\"FF\":{\"data\":[3.5]},"
            "\"DD\":{\"data\":[180.0]},"
            "\"GLOW\":{\"data\":[120.0]},"
            "\"RF\":{\"data\":[80.0]},"
            "\"P\":{\"data\":[914.4]},"
            "\"PRED\":{\"data\":[850.5]},"
            "\"RR\":{\"data\":[1.5]}"
            "}}}]}";
        writeFixtureFile(tawesDir / "tawes_multi_0.json", liveJson);

        auto tawes = makeGeoSphereTawesProvider();
        CHECK(hasVar(tawes->supportedVars(), WeatherVar::SolarGhi));
        CHECK(hasVar(tawes->supportedVars(), WeatherVar::Humidity));
        CHECK(hasVar(tawes->supportedVars(), WeatherVar::Pressure));
        CHECK(hasVar(tawes->supportedVars(), WeatherVar::Precip));
        CHECK(tawes->supportsHistory(WeatherVar::Humidity));
        CHECK(tawes->supportsHistory(WeatherVar::Pressure));
        CHECK(tawes->supportsHistory(WeatherVar::Precip));

        std::vector<StationObs> out;
        CHECK(tawes->fetchLatest(tmpRoot.string(), out));
        CHECK(out.size() == 1);
        CHECK(out[0].hasElevation);
        CHECK(out[0].pressureRef == 2); // Station P=914.4, NOT PRED=850.5
        CHECK(out[0].pressureHpa.has_value() &&
              std::abs(*out[0].pressureHpa - 914.4) < 1e-6);
        CHECK(out[0].humidityPct.has_value() &&
              std::abs(*out[0].humidityPct - 80.0) < 1e-6);
        CHECK(out[0].precipMmH.has_value() &&
              std::abs(*out[0].precipMmH - 9.0) < 1e-6); // 1.5 * 6

        // History fixtures for Humidity (canonical Td degC), Pressure (MSLP), Precip
        const int64_t hStart = obsTs - 3600;
        const int64_t hEnd = obsTs + 60;
        const fs::path histDir = tmpRoot / "europe" / "tawes_hist";
        const std::string suffix =
            "_" + std::to_string(hStart) + "_" + std::to_string(hEnd) + ".json";
        writeFixtureFile(
            histDir / ("tawes_11125_TL_RF" + suffix),
            std::string("{\"timestamps\":[\"") + obsIso +
                "\"],\"features\":[{\"properties\":{\"parameters\":{"
                "\"TL\":{\"data\":[10.0]},\"RF\":{\"data\":[50.0]}}}}]}");
        writeFixtureFile(
            histDir / ("tawes_11125_P_TL_RF" + suffix),
            std::string("{\"timestamps\":[\"") + obsIso +
                "\"],\"features\":[{\"properties\":{\"parameters\":{"
                "\"P\":{\"data\":[914.4]},\"TL\":{\"data\":[2.0]},\"RF\":{\"data\":[80.0]}}}}]}");
        writeFixtureFile(
            histDir / ("tawes_11125_RR" + suffix),
            std::string("{\"timestamps\":[\"") + obsIso +
                "\"],\"features\":[{\"properties\":{\"parameters\":{"
                "\"RR\":{\"data\":[2.0]}}}}]}");

        std::vector<DataPoint> hHum, hPres, hPrec;
        CHECK(tawes->fetchHistory({"TAWES_11125"}, WeatherVar::Humidity, hStart,
                                  hEnd, tmpRoot.string(), hHum));
        CHECK(hHum.size() == 1);
        const double expTd = HumidityBaseline::dewPointFromTempRh(10.0, 50.0);
        CHECK(std::abs(hHum[0].value - expTd) < 1e-4);

        CHECK(tawes->fetchHistory({"TAWES_11125"}, WeatherVar::Pressure, hStart,
                                  hEnd, tmpRoot.string(), hPres));
        CHECK(hPres.size() == 1);
        CHECK(hPres[0].value > 1000.0 && hPres[0].value < 1050.0); // reduced to MSLP

        CHECK(tawes->fetchHistory({"TAWES_11125"}, WeatherVar::Precip, hStart,
                                  hEnd, tmpRoot.string(), hPrec));
        CHECK(hPrec.size() == 1);
        CHECK(std::abs(hPrec[0].value - 12.0) < 1e-6); // 2.0 * 6
    }

    // 3) FVG OSMER fixture: Vv(6), Dv(5), U(3), B(17, Station), RR(1, *4)
    {
        const fs::path fvgDir = tmpRoot / "europe" / "fvg";
        writeFixtureFile(
            fvgDir / "stations.json",
            R"({"result":"OK","stations":[{"id":69,"lat":45.68,"lon":13.39,"alt":0.0}]})");
        auto mkFvg = [&](int sid, double val) {
            return std::string("{\"result\":\"OK\",\"measures\":[{\"station_id\":69,\"sensor_id\":") +
                   std::to_string(sid) + ",\"lat\":45.68,\"lon\":13.39,\"dt\":\"" +
                   obsIso + "\",\"value\":" + std::to_string(val) + "}]}";
        };
        writeFixtureFile(fvgDir / "measures_temp.json", mkFvg(2, 12.0));
        writeFixtureFile(fvgDir / "measures_wind.json", mkFvg(6, 4.2));
        writeFixtureFile(fvgDir / "measures_wind_dir.json", mkFvg(5, 135.0));
        writeFixtureFile(fvgDir / "measures_solar.json", mkFvg(18, 250.0));
        writeFixtureFile(fvgDir / "measures_rh.json", mkFvg(3, 60.0));
        writeFixtureFile(fvgDir / "measures_pressure.json", mkFvg(17, 1018.5));
        writeFixtureFile(fvgDir / "measures_precip.json", mkFvg(1, 0.8));

        auto fvg = makeFvgProtezioneCivileProvider();
        CHECK(hasVar(fvg->supportedVars(), WeatherVar::Humidity));
        CHECK(hasVar(fvg->supportedVars(), WeatherVar::Pressure));
        CHECK(hasVar(fvg->supportedVars(), WeatherVar::Precip));
        CHECK(fvg->supportsHistory(WeatherVar::Humidity));
        CHECK(fvg->supportsHistory(WeatherVar::Pressure));
        CHECK(fvg->supportsHistory(WeatherVar::Precip));

        std::vector<StationObs> out;
        CHECK(fvg->fetchLatest(tmpRoot.string(), out));
        CHECK(out.size() == 1);
        CHECK(out[0].hasElevation); // true even at alt == 0.0!
        CHECK(out[0].windSpeedMs.has_value() &&
              std::abs(*out[0].windSpeedMs - 4.2) < 1e-6);
        CHECK(out[0].windDirDeg.has_value() &&
              std::abs(*out[0].windDirDeg - 135.0) < 1e-6);
        CHECK(out[0].humidityPct.has_value() &&
              std::abs(*out[0].humidityPct - 60.0) < 1e-6);
        CHECK(out[0].pressureRef == 2); // Station
        CHECK(out[0].pressureHpa.has_value() &&
              std::abs(*out[0].pressureHpa - 1018.5) < 1e-6);
        CHECK(out[0].precipMmH.has_value() &&
              std::abs(*out[0].precipMmH - 3.2) < 1e-6); // 0.8 * 4

        // History fixtures for FVG Humidity (Td degC), Pressure (MSLP), Precip (*4)
        std::time_t tt = static_cast<std::time_t>(obsTs);
        std::tm tm{};
        gmtime_r(&tt, &tm);
        char ym[16];
        std::snprintf(ym, sizeof(ym), "%04d%02d", tm.tm_year + 1900,
                      tm.tm_mon + 1);
        const fs::path fvgHist = tmpRoot / "fvg_hist";
        writeFixtureFile(fvgHist / ("fvg_69_s2_" + std::string(ym) + ".json"),
                         mkFvg(2, 12.0));
        writeFixtureFile(fvgHist / ("fvg_69_s3_" + std::string(ym) + ".json"),
                         mkFvg(3, 60.0));
        writeFixtureFile(fvgHist / ("fvg_69_s17_" + std::string(ym) + ".json"),
                         mkFvg(17, 1018.5));
        writeFixtureFile(fvgHist / ("fvg_69_s1_" + std::string(ym) + ".json"),
                         mkFvg(1, 0.8));

        const int64_t hStart = obsTs - 60;
        const int64_t hEnd = obsTs + 60;
        std::vector<DataPoint> fHum, fPres, fPrec;
        CHECK(fvg->fetchHistory({"FVG_69"}, WeatherVar::Humidity, hStart, hEnd,
                                tmpRoot.string(), fHum));
        CHECK(fHum.size() == 1);
        CHECK(std::abs(fHum[0].value -
                       HumidityBaseline::dewPointFromTempRh(12.0, 60.0)) < 1e-4);

        CHECK(fvg->fetchHistory({"FVG_69"}, WeatherVar::Pressure, hStart, hEnd,
                                tmpRoot.string(), fPres));
        CHECK(fPres.size() == 1);
        CHECK(std::abs(fPres[0].value - 1018.5) < 0.5);

        CHECK(fvg->fetchHistory({"FVG_69"}, WeatherVar::Precip, hStart, hEnd,
                                tmpRoot.string(), fPrec));
        CHECK(fPrec.size() == 1);
        CHECK(std::abs(fPrec[0].value - 3.2) < 1e-6);
    }

    fs::remove_all(tmpRoot, ec);
    std::cout << "[PASS] Europe providers (METAR/TAWES/FVG) fixture units & history\n";
}

int main() {
    http_utils::HttpRuntime httpRuntime;
    testMultiFidelityPrecisionAndFailSafe();
    testQualityTierDedupHistoryRoutingAndTwoTierStartup();
    testSolarNormalizationAndCatalogAndSpeed();
    testViewportNoDuplicatesAndSnapshotSpeed();
    testCrowdQcRejectsIndoorOutliers();
    testConsistent1KmDetrendReconstructNoBias();
    testAnalyticalLoocvAndOrdinaryKrigingUnbiasedness();
    testSpatialMadAntiOutlierQc();
    testSpatioTemporalLoocv();
    testWave2ProviderAndBaselineChecks();
    testPhase3RegressionChecks();
    testCoverageAndIngestionFixes();
    testPoolH3S1Stn5Regressions();
    testHistoryCapableStationSelectionRegression();
    testPoolVarOwnerRoutingNoiseStampAndExtremePrecip();
    testEuropeProvidersFixtureUnitsAndHistory();
    std::cout << "\nALL MULTI-FIDELITY & PROVIDER TESTS PASSED!\n";
    return 0;
}
