#include "dataset.hpp"
#include "elevation.hpp"
#include "gp_datasets.hpp"
#include "kriging.hpp"
#include "solar_baseline.hpp"
#include "gp_kriging.hpp"
#include "solar.hpp"

#include <glm/geometric.hpp>

#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <vector>

#define CHECK(cond)                                                            \
    do {                                                                       \
        if (!(cond)) {                                                         \
            std::cerr << "[FAIL] " << __FILE__ << ":" << __LINE__ << ": "      \
                      << #cond << '\n';                                        \
            std::exit(1);                                                      \
        }                                                                      \
    } while (0)

namespace {

// Pure C++ UTC civil date -> Unix timestamp (seconds since 1970-01-01T00:00:00Z)
int64_t utcTimestamp(int year, unsigned month, unsigned day, int hour, int min,
                     int sec) {
    int y = year - (month <= 2 ? 1 : 0);
    int era = (y >= 0 ? y : y - 399) / 400;
    unsigned yoe = static_cast<unsigned>(y - era * 400);
    unsigned doy =
        (153 * (month + (month > 2 ? -3 : 9)) + 2) / 5 + day - 1;
    unsigned doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    int64_t days = static_cast<int64_t>(era) * 146097 +
                   static_cast<int64_t>(doe) - 719468;
    return days * 86400 + hour * 3600 + min * 60 + sec;
}

void testSphericalGPInterpolationAndUncertainty() {
    const std::vector<GeoObservation> obs = {
        {45.4642, 9.1900, 65.0, "Milan"},
        {51.5074, -0.1278, 82.0, "London"},
        {40.7128, -74.0060, 95.0, "New York"},
        {35.6762, 139.6503, 55.0, "Tokyo"},
        {-33.8688, 151.2093, 70.0, "Sydney"},
        {-23.5505, -46.6333, 25.0, "Sao Paulo"},
        {1.3521, 103.8198, 110.0, "Singapore"},
    };

    for (bool matern52 : {false, true}) {
        GPHyperparams hp;
        hp.lengthScaleKm = 2000.0;
        hp.signalStd = 25.0;
        hp.noiseStd = 1e-3;
        hp.matern52 = matern52;

        SphericalGP gp;
        gp.fit(obs, hp);
        CHECK(gp.isFitted());
        CHECK(gp.observationCount() == obs.size());

        // 1. Interpolation accuracy at training points
        for (const auto &o : obs) {
            const GPPrediction p = gp.predict(o.latDeg, o.lonDeg);
            CHECK(std::isfinite(p.mean));
            CHECK(std::isfinite(p.stdDev));
            CHECK(std::abs(p.mean - o.value) < 0.05);
            CHECK(p.stdDev >= 0.0);
        }

        // 2. Positive uncertainty away from training points & monotonic growth
        //    from training point -> nearby -> distant ocean
        const GPPrediction atMilan = gp.predict(45.4642, 9.1900);
        const GPPrediction nearMilan = gp.predict(46.0, 9.8);       // ~80 km
        const GPPrediction farOcean = gp.predict(-55.0, -135.0);    // S. Pacific

        CHECK(nearMilan.stdDev > 0.0);
        CHECK(farOcean.stdDev > 0.0);
        CHECK(atMilan.stdDev < nearMilan.stdDev);
        CHECK(nearMilan.stdDev < farOcean.stdDev);
        CHECK(farOcean.stdDev <= hp.signalStd * 1.05);
    }

    std::cout << "[PASS] Spherical GP interpolation accuracy & uncertainty\n";
}

void testSphericalGPCholeskyStabilityAndGrid() {
    // Coincident/near-duplicate points + zero noise stress-tests Cholesky jitter
    const std::vector<GeoObservation> degenerateObs = {
        {48.8566, 2.3522, 60.0, "Paris-A"},
        {48.8566, 2.3522, 60.0, "Paris-B"},
        {48.8566001, 2.3522001, 61.0, "Paris-C"},
        {52.5200, 13.4050, 58.0, "Berlin"},
        {40.4168, -3.7038, 45.0, "Madrid"},
    };

    GPHyperparams hp;
    hp.lengthScaleKm = 1500.0;
    hp.signalStd = 20.0;
    hp.noiseStd = 0.0; // Force jitter fallback for rank-deficient K
    hp.matern52 = true;

    SphericalGP degenerateGp;
    degenerateGp.fit(degenerateObs, hp);
    CHECK(degenerateGp.isFitted());

    const GPPrediction pParis = degenerateGp.predict(48.8566, 2.3522);
    const GPPrediction pAntipode = degenerateGp.predict(-48.8566, -177.6478);
    CHECK(std::isfinite(pParis.mean));
    CHECK(std::isfinite(pParis.stdDev) && pParis.stdDev >= 0.0);
    CHECK(std::isfinite(pAntipode.mean));
    CHECK(std::isfinite(pAntipode.stdDev) && pAntipode.stdDev > 0.0);

    // Full curated GDP dataset fit + equirectangular grid + nearest neighbors
    const auto gdpObs = makeGdpPerCapitaDataset();
    CHECK(gdpObs.size() >= 80);

    GPHyperparams gdpHp;
    gdpHp.lengthScaleKm = 1200.0;
    gdpHp.signalStd = 30.0;
    gdpHp.noiseStd = 5.0;
    gdpHp.matern52 = false;

    SphericalGP gdpGp;
    gdpGp.fit(gdpObs, gdpHp);
    CHECK(gdpGp.isFitted());

    std::vector<float> rg;
    float minVal = 0.0f;
    float maxVal = 0.0f;
    const int w = 36;
    const int h = 19;
    gdpGp.evaluateEquirectangularGrid(w, h, rg, minVal, maxVal);
    CHECK(rg.size() == static_cast<size_t>(w * h * 2));
    CHECK(std::isfinite(minVal) && std::isfinite(maxVal) && maxVal > minVal);
    for (size_t i = 0; i < static_cast<size_t>(w * h); ++i) {
        CHECK(std::isfinite(rg[i * 2 + 0]));
        CHECK(std::isfinite(rg[i * 2 + 1]));
        CHECK(rg[i * 2 + 1] >= 0.0f && rg[i * 2 + 1] <= 1.0f);
    }

    const auto nearest = gdpGp.nearestObservations(45.4642, 9.1900, 3);
    CHECK(nearest.size() == 3);

    std::cout << "[PASS] Spherical GP Cholesky stability & equirectangular grid ("
              << gdpObs.size() << " GDP anchors)\n";
}

void testSolarEphemeris() {
    struct SolarCase {
        const char *name;
        int64_t ts;
        double expectedLatDeg;
        double latTolDeg;
    };

    const SolarCase cases[] = {
        {"June solstice 2025", utcTimestamp(2025, 6, 21, 12, 0, 0), 23.44, 0.5},
        {"December solstice 2025", utcTimestamp(2025, 12, 21, 12, 0, 0), -23.44,
         0.5},
        {"Vernal equinox 2025", utcTimestamp(2025, 3, 20, 9, 1, 0), 0.0, 0.5},
        {"Autumnal equinox 2025", utcTimestamp(2025, 9, 22, 18, 19, 0), 0.0,
         0.5},
    };

    constexpr double kDegToRad = 3.14159265358979323846 / 180.0;

    for (const auto &c : cases) {
        const SolarPosition pos = computeSolarPositionUTC(c.ts);
        CHECK(std::isfinite(pos.subsolarLatDeg));
        CHECK(std::isfinite(pos.subsolarLonDeg));
        CHECK(std::abs(pos.subsolarLatDeg - c.expectedLatDeg) <= c.latTolDeg);
        CHECK(pos.subsolarLonDeg >= -180.0 && pos.subsolarLonDeg <= 180.0);

        const float len = glm::length(pos.sunDir);
        CHECK(std::isfinite(len));
        CHECK(std::abs(len - 1.0f) < 1e-4f);

        // Verify sunDir matches Earth coordinate convention:
        // +Y = North Pole, +X = 0°N 0°E, -Z = 0°N 90°E
        const double latRad = pos.subsolarLatDeg * kDegToRad;
        const double lonRad = pos.subsolarLonDeg * kDegToRad;
        const float expectedX =
            static_cast<float>(std::cos(latRad) * std::cos(lonRad));
        const float expectedY = static_cast<float>(std::sin(latRad));
        const float expectedZ =
            static_cast<float>(-std::cos(latRad) * std::sin(lonRad));

        CHECK(std::abs(pos.sunDir.x - expectedX) < 1e-3f);
        CHECK(std::abs(pos.sunDir.y - expectedY) < 1e-3f);
        CHECK(std::abs(pos.sunDir.z - expectedZ) < 1e-3f);
    }

    // At 12:00 UTC near solstice, subsolar longitude should be close to 0°
    // (within equation-of-time ~±5°)
    const SolarPosition juneNoon =
        computeSolarPositionUTC(utcTimestamp(2025, 6, 21, 12, 0, 0));
    CHECK(std::abs(juneNoon.subsolarLonDeg) < 5.0);

    std::cout << "[PASS] Solar ephemeris (solstices, equinoxes, unit sunDir)\n";
}

void testElevationZoomHelpers() {
    const double mEq14 = ElevationService::metersPerPixelAtZoom(14, 0.0);
    const double m45_14 = ElevationService::metersPerPixelAtZoom(14, 45.0);
    CHECK(mEq14 > 9.0 && mEq14 < 10.0);
    CHECK(m45_14 > 6.5 && m45_14 < 7.0);

    CHECK(ElevationService::zoomForResolutionMeters(10.0, 0.0, 8, 14) == 14);
    CHECK(ElevationService::zoomForResolutionMeters(10.0, 45.0, 8, 14) == 14);
    CHECK(ElevationService::zoomForResolutionMeters(10000.0, 0.0, 8, 14) == 8);
    CHECK(ElevationService::zoomForResolutionMeters(0.5, 0.0, 8, 14) == 14);

    std::cout << "[PASS] Elevation zoom-selection helpers (10m z=14, clamping)\n";
}

void testSolarBaselinePhysics() {
    // 1. Ineichen-Perez midday clear-sky GHI at 45N (June 21 11:00 UTC)
    const int64_t juneNoon = utcTimestamp(2025, 6, 21, 11, 0, 0);
    const int64_t juneMidnight = utcTimestamp(2025, 6, 21, 0, 0, 0);
    const ClearSkyResult csNoon =
        evaluateClearSky(45.0, 10.0, 100.0, juneNoon);
    CHECK(csNoon.ghi > 800.0 && csNoon.ghi < 1100.0);
    CHECK(csNoon.direct > csNoon.diffuse);
    const ClearSkyResult csNight =
        evaluateClearSky(45.0, 10.0, 100.0, juneMidnight);
    CHECK(csNight.ghi == 0.0 && csNight.inShadow);

    // 2. Cloud-aware Erbs separation: shadowed slope (40 deg horizon)
    HorizonProfile steepHp{};
    steepHp.horizonElevRad.fill(40.0 * (3.14159265358979323846 / 180.0));
    const int64_t equNoon = utcTimestamp(2025, 3, 20, 11, 20, 0); // sun ~45 deg? Let's use ~30 deg
    const int64_t springMorning = utcTimestamp(2025, 3, 20, 9, 0, 0);
    const ClearnessReconstruction clearFlat = reconstructSolarIrradiance(
        45.0, 10.0, 500.0, springMorning, 1.0, 0.0, HorizonProfile{}, false);
    const ClearnessReconstruction clearShadow = reconstructSolarIrradiance(
        45.0, 10.0, 500.0, springMorning, 1.0, 0.0, steepHp, false);
    // Under clear sky, shadow blocks direct beam -> large drop
    CHECK(clearShadow.mean < 0.5 * clearFlat.mean);

    const ClearnessReconstruction overcastFlat = reconstructSolarIrradiance(
        45.0, 10.0, 500.0, springMorning, 0.20, 0.0, HorizonProfile{}, false);
    const ClearnessReconstruction overcastShadow = reconstructSolarIrradiance(
        45.0, 10.0, 500.0, springMorning, 0.20, 0.0, steepHp, false);
    // Under overcast sky (k_t=0.20), Erbs gives ~98% diffuse -> nearly equal
    CHECK(overcastShadow.mean > 0.90 * overcastFlat.mean);

    // 3. Snow-aware albedo & Linke turbidity
    CHECK(std::abs(estimateSurfaceAlbedo(45.0, 500.0, 15, 15.0) - 0.20) < 1e-6);
    CHECK(std::abs(estimateSurfaceAlbedo(45.0, 500.0, 15, -10.0) - 0.60) < 1e-6);
    CHECK(estimateLinkeTurbidity(45.0, 3500.0, 180) <
          estimateLinkeTurbidity(45.0, 0.0, 180));

    // 4. Low-sun monotonicity, magnitude, and Erbs/Ineichen-Perez consistency
    //    (Sacile 45.9563N, 12.5069E on 2026-12-27 15:00..15:20 UTC)
    double prevGhi = 1e9;
    for (int min : {0, 5, 10, 12, 15, 20}) {
        const int64_t ts = utcTimestamp(2026, 12, 27, 15, min, 0);
        const ClearSkyResult cs =
            evaluateClearSky(45.9563, 12.5069, 25.0, ts, HorizonProfile{}, false);
        const ClearnessReconstruction rec = reconstructSolarIrradiance(
            45.9563, 12.5069, 25.0, ts, 1.0, 0.0, HorizonProfile{}, false);
        CHECK(cs.ghi <= prevGhi + 1e-9);
        CHECK(std::abs(rec.mean - cs.ghi) < 1e-6);
        prevGhi = cs.ghi;
    }
    const int64_t sacile1512 = utcTimestamp(2026, 12, 27, 15, 12, 0);
    const ClearSkyResult csSacile = evaluateClearSky(
        45.9563, 12.5069, 25.0, sacile1512, HorizonProfile{}, false);
    CHECK(csSacile.ghi > 0.0 && csSacile.ghi < 15.0);

    // 5. Low-sun terrain slope stability (+2 deg vs -2 deg slope at ~2 deg sun)
    constexpr double kDegToRad = 3.14159265358979323846 / 180.0;
    const SolarAngles sa1512 = computeSolarAngles(45.9563, 12.5069, sacile1512);
    const double sunAz = sa1512.azRad;
    const double tiltRad = 2.0 * kDegToRad;
    HorizonProfile hpFace{};
    hpFace.slopeRad = tiltRad;
    hpFace.normal = glm::normalize(glm::dvec3(
        std::sin(tiltRad) * std::sin(sunAz),
        std::sin(tiltRad) * std::cos(sunAz),
        std::cos(tiltRad)));
    HorizonProfile hpAway{};
    hpAway.slopeRad = tiltRad;
    hpAway.normal = glm::normalize(glm::dvec3(
        -std::sin(tiltRad) * std::sin(sunAz),
        -std::sin(tiltRad) * std::cos(sunAz),
        std::cos(tiltRad)));
    const ClearnessReconstruction recFace = reconstructSolarIrradiance(
        45.9563, 12.5069, 25.0, sacile1512, 1.0, 0.0, hpFace, true);
    const ClearnessReconstruction recAway = reconstructSolarIrradiance(
        45.9563, 12.5069, 25.0, sacile1512, 1.0, 0.0, hpAway, true);
    CHECK(std::abs(recFace.mean - recAway.mean) < 5.0);

    // 6. Smooth solar-disc penumbra across horizon edge
    const SolarAngles saSpring = computeSolarAngles(45.0, 10.0, springMorning);
    HorizonProfile hpBelow{}, hpMid{}, hpAbove{};
    hpBelow.horizonElevRad.fill(saSpring.elevRad - 0.5 * kDegToRad);
    hpMid.horizonElevRad.fill(saSpring.elevRad);
    hpAbove.horizonElevRad.fill(saSpring.elevRad + 0.5 * kDegToRad);
    const ClearSkyResult csBelow =
        evaluateClearSky(45.0, 10.0, 500.0, springMorning, hpBelow, false);
    const ClearSkyResult csMid =
        evaluateClearSky(45.0, 10.0, 500.0, springMorning, hpMid, false);
    const ClearSkyResult csAbove =
        evaluateClearSky(45.0, 10.0, 500.0, springMorning, hpAbove, false);
    CHECK(csBelow.ghi > csMid.ghi && csMid.ghi > csAbove.ghi);

    (void)equNoon;

    std::cout << "[PASS] Solar baseline physics (Ineichen-Perez, Erbs, Hay-Davies, albedo)\n";
}

void testSolarPerezAsymmetricCiAndCsvExport() {
    const int64_t noonTs = 1781784000; // 2026-06-18 12:00 UTC
    HorizonProfile hp{};
    hp.slopeRad = 0.35; // ~20 deg tilt
    hp.normal = glm::normalize(glm::dvec3(0.0, -std::sin(0.35), std::cos(0.35)));
    const ClearnessReconstruction rec = reconstructSolarIrradiance(
        45.5, 12.0, 250.0, noonTs, 0.25, 0.30, hp, true);
    CHECK(std::isfinite(rec.mean) && rec.mean > 0.0);
    CHECK(rec.ci95Low >= 0.0);
    CHECK(rec.ci95Low <= rec.mean && rec.mean <= rec.ci95High);

    DatasetDisplayConfig cfg;
    cfg.id = "solar_ghi";
    cfg.name = "Solar GHI";
    cfg.unit = "W/m2";
    ExportRow row{};
    row.timestampSec = noonTs;
    row.estimate = rec.mean;
    row.stdDev = rec.stdDev;
    row.ci95Low = rec.ci95Low;
    row.ci95High = rec.ci95High;
    row.clearnessIndex = 0.25;
    row.solarElevDeg = 60.0;
    row.solarAzDeg = 180.0;
    row.hasSolarMeta = true;

    const std::string tmpCsv = "/tmp/test_solar_export.csv";
    CHECK(exportTimeSeriesCsv(tmpCsv, cfg, 45.5, 12.0, 250.0, "Matern3/2",
                              250.0, 4.0, 0.01, 0.05, {row}));
    std::ifstream in(tmpCsv);
    std::string content((std::istreambuf_iterator<char>(in)),
                        std::istreambuf_iterator<char>());
    CHECK(content.find("clearness_kt,solar_elev_deg,solar_az_deg") !=
          std::string::npos);
    std::remove(tmpCsv.c_str());

    std::cout << "[PASS] Solar Perez, asymmetric CI95, and CSV solar columns\n";
}

void testSpatioTemporalKrigingDiversityAndUnifiedExport() {
    // 1. Dense 15-min multi-station dataset: verify querySpatioTemporal does not
    //    collapse onto 1 station and fitSpatioTemporalLOOCV sees multi-hour lags.
    std::vector<KrigingSample> samples;
    const int64_t t0 = utcTimestamp(2025, 12, 1, 0, 0, 0);
    // 8 stations at 3..30 km from (46.04, 12.53), 15-min cadence for 3 days
    for (int s = 0; s < 8; ++s) {
        const double lat = 46.04 + (s - 3.5) * 0.04;
        const double lon = 12.53 + ((s % 2 == 0) ? 0.04 : -0.04);
        const std::string sid = "STN_" + std::to_string(s);
        for (int step = 0; step < 3 * 96; ++step) {
            const int64_t ts = t0 + step * 900;
            const double val = 1.5 * std::sin(step * 0.05 + s * 0.2);
            samples.push_back({lat, lon, 150.0, val, ts, sid, 0.05});
        }
    }

    LocalKriging lk;
    VariogramParams vp;
    vp.rangeKm = 60.0;
    vp.timeRangeHours = 6.0;
    vp.sill = 2.0;
    vp.nugget = 0.1;
    lk.build({samples.begin(), samples.begin() + 64}, vp, ElevationPrior{});
    const VariogramParams fitted = lk.fitSpatioTemporalLOOCV(
        samples, LocalKriging::HyperparamPriors::forTemperature());
    CHECK(fitted.sill > 1e-4 && fitted.sill < 20.0);
    CHECK(fitted.rangeKm > 15.0);

    // Query at midpoint with >100 samples in window: per-station cap (3) must
    // pull multiple stations and keep uncertainty well below prior sill sqrt.
    const int64_t tQuery = t0 + 36 * 3600;
    std::vector<KrigingSample> win;
    for (const auto &sp : samples) {
        if (std::abs(sp.timestampSec - tQuery) <= 6 * 3600) {
            win.push_back(sp);
        }
    }
    const KrigingResult kr =
        lk.querySpatioTemporal(46.04, 12.53, 150.0, tQuery, win, 48);
    CHECK(kr.valid);
    CHECK(kr.stationsUsed == 48);
    CHECK(kr.stdDev < std::sqrt(fitted.sill));

    // 2. Unified CSV export includes baseline columns
    UnifiedExportRow ur{};
    ur.timestampSec = tQuery;
    ur.solarPoaWm2 = 120.0;
    ur.solarPoaStdWm2 = 15.0;
    ur.solarPoaCi95Low = 90.0;
    ur.solarPoaCi95High = 150.0;
    ur.solarPoaBaselineWm2 = 250.0;
    ur.ghiWm2 = 115.0;
    ur.ghiBaselineWm2 = 240.0;
    ur.tempC = 8.5;
    ur.tempStdC = 0.7;
    ur.tempCi95Low = 7.1;
    ur.tempCi95High = 9.9;
    ur.tempBaselineC = 7.9;
    const std::string tmpUnified = "/tmp/test_unified_baseline.csv";
    CHECK(exportUnifiedSiteCsv(tmpUnified, 46.04, 12.53, 150.0, 0.98, {},
                               true, true, true, "Matern32", 45.0, 6.0, 0.01,
                               0.08, "Matern32", 60.0, 8.0, 0.2, 2.0, {ur}));
    std::ifstream inU(tmpUnified);
    std::string contentU((std::istreambuf_iterator<char>(inU)),
                         std::istreambuf_iterator<char>());
    CHECK(contentU.find("solar_poa_baseline_wm2") != std::string::npos);
    CHECK(contentU.find("ghi_baseline_wm2") != std::string::npos);
    CHECK(contentU.find("temp_baseline_c") != std::string::npos);
    std::remove(tmpUnified.c_str());

    std::cout << "[PASS] Spatio-temporal Kriging diversity & unified baseline CSV\n";
}

void testMultiVariableUnifiedCsvExport() {
    UnifiedExportRow ur{};
    ur.timestampSec = 1766966400;
    ur.solarPoaWm2 = 420.0;
    ur.tempC = 14.5;
    ur.windMs = 5.2;
    ur.pressureMslpHpa = 1016.2;
    ur.pressureStationHpa = 998.1;
    ur.rhPct = 68.0;
    ur.dewPointC = 8.6;
    ur.vpdHpa = 5.3;
    ur.precipMmH = 0.4;
    ur.precipPop = 0.65;
    ur.cloudTotalPct = 42.0;

    UnifiedExportExtra extra{};
    extra.includeWind = true;
    extra.includePressure = true;
    extra.includeHumidity = true;
    extra.includePrecip = true;
    extra.includeClouds = true;
    extra.timezone = "Europe/Rome";
    extra.stepSec = 3600;
    extra.startDate = "2026-12-28";
    extra.endDate = "2026-12-29";
    extra.generatedUtc = "2026-12-29T23:00:00Z";

    const std::string tmpPath = "/tmp/test_multivar_unified.csv";
    CHECK(exportUnifiedSiteCsv(tmpPath, 46.04, 12.53, 150.0, 0.98, {}, true,
                               true, true, "Matern32", 45.0, 6.0, 0.01, 0.08,
                               "Matern32", 60.0, 8.0, 0.2, 2.0, {ur},
                               "cloud_nwp", &extra));
    std::ifstream in(tmpPath);
    std::string content((std::istreambuf_iterator<char>(in)),
                        std::istreambuf_iterator<char>());
    CHECK(content.find("timezone=Europe/Rome") != std::string::npos);
    CHECK(content.find("wind_ms") != std::string::npos);
    CHECK(content.find("pressure_mslp_hpa") != std::string::npos);
    CHECK(content.find("rh_pct") != std::string::npos);
    CHECK(content.find("precip_mmh") != std::string::npos);
    CHECK(content.find("cloud_total_pct") != std::string::npos);
    std::remove(tmpPath.c_str());

    std::cout << "[PASS] Multi-variable unified CSV export (all 7 variables + metadata)\n";
}

} // namespace

int main() {
    testSphericalGPInterpolationAndUncertainty();
    testSphericalGPCholeskyStabilityAndGrid();
    testSolarEphemeris();
    testElevationZoomHelpers();
    testSolarBaselinePhysics();
    testSolarPerezAsymmetricCiAndCsvExport();
    testSpatioTemporalKrigingDiversityAndUnifiedExport();
    testMultiVariableUnifiedCsvExport();
    return 0;
}
