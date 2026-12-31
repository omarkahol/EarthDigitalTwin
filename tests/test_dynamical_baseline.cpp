#include "dynamical_baseline.hpp"
#include "multifidelity.hpp"
#include "pressure_baseline.hpp"

#include <cassert>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <vector>

namespace {

void testBrightSkyJsonParsingAndDistGate() {
    const std::string json = R"({
        "weather": [
            {
                "timestamp": "2026-12-20T00:00:00+00:00",
                "temperature": 2.0,
                "dew_point": -0.3,
                "wind_speed": 7.2,
                "pressure_msl": 997.4,
                "precipitation": 0.4
            },
            {
                "timestamp": "2026-12-20T01:00:00+00:00",
                "temperature": 4.0,
                "dew_point": 1.7,
                "wind_speed": 10.8,
                "pressure_msl": 999.4,
                "precipitation": null
            }
        ],
        "sources": [
            {"id": 7160, "distance": 177501}
        ]
    })";

    // Unconstrained (maxDistMeters = 0): parses 177.5 km station.
    std::vector<DynamicalSample> series;
    double minDistKm = -1.0;
    assert(DynamicalBaseline::parseBrightSkyJson(json, series, &minDistKm, 0));
    assert(series.size() == 2);
    assert(std::abs(minDistKm - 177.501) < 1e-3);
    assert(series[0].source == DynamicalSource::BrightSky);
    assert(series[0].valid);
    assert(series[0].hasTemp && std::abs(series[0].tempC - 2.0) < 1e-6);
    assert(series[0].hasDewPoint &&
           std::abs(series[0].dewPointC - (-0.3)) < 1e-6);
    // 7.2 km/h -> 2.0 m/s
    assert(series[0].hasWind && std::abs(series[0].windMs - 2.0) < 1e-6);
    assert(series[0].hasPressure &&
           std::abs(series[0].pressureMslpHpa - 997.4) < 1e-6);
    assert(series[0].hasPrecip &&
           std::abs(series[0].precipMmH - 0.4) < 1e-6);

    assert(series[1].valid);
    assert(series[1].hasTemp && std::abs(series[1].tempC - 4.0) < 1e-6);
    assert(series[1].hasWind && std::abs(series[1].windMs - 3.0) < 1e-6);
    assert(!series[1].hasPrecip);

    // 50 km distance gate rejects the 177.5 km cross-Alpine station.
    std::vector<DynamicalSample> gated;
    assert(!DynamicalBaseline::parseBrightSkyJson(json, gated, &minDistKm,
                                                  50000));
    assert(gated.empty());
    assert(std::abs(minDistKm - 177.501) < 1e-3);

    // Nearby 12 km station passes the 50 km gate.
    const std::string nearJson = R"({
        "weather": [
            {"timestamp": "2026-12-20T00:00:00+00:00", "temperature": 5.5}
        ],
        "sources": [{"id": 1001, "distance": 12000}]
    })";
    assert(DynamicalBaseline::parseBrightSkyJson(nearJson, gated, &minDistKm,
                                                 50000));
    assert(gated.size() == 1);
    assert(std::abs(minDistKm - 12.0) < 1e-3);
}

void testNasaPowerJsonBudoiaAndDenver() {
    // Real-format NASA POWER hourly JSON (Budoia 372.49 m, including -999 fill).
    const std::string budoiaJson = R"({
        "type": "Feature",
        "geometry": {"type": "Point", "coordinates": [12.531, 46.044, 372.49]},
        "properties": {
            "parameter": {
                "T2M": {"2025010100": 2.62, "2025010101": 2.48, "2025010102": -999.0},
                "T2MDEW": {"2025010100": -0.68, "2025010101": -0.59, "2025010102": -999.0},
                "WS10M": {"2025010100": 1.12, "2025010101": 1.17, "2025010102": -999.0},
                "PS": {"2025010100": 98.57, "2025010101": 98.58, "2025010102": -999.0},
                "PRECTOTCORR": {"2025010100": 0.0, "2025010101": 0.35, "2025010102": -999.0}
            }
        }
    })";

    std::vector<DynamicalSample> series;
    assert(DynamicalBaseline::parseNasaPowerJson(budoiaJson, 46.0438, series));
    // Hour 02 is all -999 fill values -> filtered out.
    assert(series.size() == 2);
    assert(series[0].source == DynamicalSource::NasaPower);
    assert(series[1].timestampSec - series[0].timestampSec == 3600);
    assert(series[0].hasTemp && std::abs(series[0].tempC - 2.62) < 1e-6);
    assert(series[0].hasDewPoint &&
           std::abs(series[0].dewPointC - (-0.68)) < 1e-6);
    assert(series[0].hasWind && std::abs(series[0].windMs - 1.12) < 1e-6);
    assert(series[1].hasPrecip && std::abs(series[1].precipMmH - 0.35) < 1e-6);

    // PS = 98.57 kPa = 985.7 hPa at 372.49 m -> MSLP ~ 1031.8 hPa.
    const double expectedMslp =
        PressureBaseline::stationToMslp(985.7, 372.49, 2.62, 46.0438);
    assert(series[0].hasPressure);
    assert(std::abs(series[0].pressureMslpHpa - expectedMslp) < 1e-6);
    assert(series[0].pressureMslpHpa > 1020.0 &&
           series[0].pressureMslpHpa < 1045.0);

    // High-altitude Denver fixture (2094.96 m, PS ~ 78.9 kPa -> MSLP ~ 1020 hPa).
    const std::string denverJson = R"({
        "type": "Feature",
        "geometry": {"type": "Point", "coordinates": [-104.99, 39.739, 2094.96]},
        "properties": {
            "parameter": {
                "T2M": {"2025010100": -5.03},
                "T2MDEW": {"2025010100": -11.79},
                "WS10M": {"2025010100": 3.26},
                "PS": {"2025010100": 78.90},
                "PRECTOTCORR": {"2025010100": 0.0}
            }
        }
    })";
    std::vector<DynamicalSample> denver;
    assert(DynamicalBaseline::parseNasaPowerJson(denverJson, 39.7392, denver));
    assert(denver.size() == 1);
    assert(denver[0].hasPressure);
    assert(denver[0].pressureMslpHpa > 1000.0 &&
           denver[0].pressureMslpHpa < 1050.0);
}

void testNoaaGfsCsvParsingAnd3hInterpolation() {
    // Real-format PacIOOS ERDDAP ncep_global_lon180 CSV fixture.
    const std::string gfsCsv =
        "time,latitude,longitude,tmp2m,rh2m,ugrd10m,vgrd10m,prmslmsl,pratesfc\n"
        "UTC,degrees_north,degrees_east,K,%,m s-1,m s-1,Pa,kg m-2 s-1\n"
        "2026-12-29T00:00:00Z,46.0,12.5,277.15,80.0,3.0,4.0,102000.0,0.0005\n"
        "2026-12-29T03:00:00Z,46.0,12.5,280.15,60.0,0.0,0.0,102300.0,0.0\n";

    std::vector<DynamicalSample> series;
    assert(DynamicalBaseline::parseNoaaGfsCsv(gfsCsv, series));
    assert(series.size() == 2);
    assert(series[0].source == DynamicalSource::NoaaGfs);
    assert(series[1].timestampSec - series[0].timestampSec == 3 * 3600);

    // 277.15 K -> 4.0 C; hypot(3,4) -> 5.0 m/s; 102000 Pa -> 1020 hPa;
    // 0.0005 kg/m2/s * 3600 -> 1.8 mm/h.
    assert(series[0].hasTemp && std::abs(series[0].tempC - 4.0) < 1e-6);
    assert(series[0].hasDewPoint && series[0].dewPointC < series[0].tempC &&
           series[0].dewPointC > -2.0);
    assert(series[0].hasWind && std::abs(series[0].windMs - 5.0) < 1e-6);
    assert(series[0].hasPressure &&
           std::abs(series[0].pressureMslpHpa - 1020.0) < 1e-6);
    assert(series[0].hasPrecip && std::abs(series[0].precipMmH - 1.8) < 1e-6);

    // 3-hourly linear interpolation at +1h (1/3 of interval).
    const DynamicalSample h1 = DynamicalBaseline::interpolateSeries(
        series, series[0].timestampSec + 3600);
    assert(h1.valid);
    assert(h1.source == DynamicalSource::NoaaGfs);
    assert(std::abs(h1.tempC - 5.0) < 1e-6);
    assert(std::abs(h1.pressureMslpHpa - 1021.0) < 1e-6);
    assert(std::abs(h1.precipMmH - 1.2) < 1e-6);
}

void testSeriesStitchingPriority() {
    // Primary (NASA POWER hourly through hour 2), Fallback (NOAA GFS covering
    // hours 0, 3, 6) -> keep POWER for hours 0..2, stitch GFS for hours 3 & 6.
    std::vector<DynamicalSample> power;
    for (int h = 0; h <= 2; ++h) {
        DynamicalSample s;
        s.timestampSec = 1700000000LL + h * 3600LL;
        s.tempC = 10.0 + h;
        s.hasTemp = true;
        s.valid = true;
        s.source = DynamicalSource::NasaPower;
        power.push_back(s);
    }
    std::vector<DynamicalSample> gfs;
    for (int h : {0, 3, 6}) {
        DynamicalSample s;
        s.timestampSec = 1700000000LL + h * 3600LL;
        s.tempC = 20.0 + h;
        s.hasTemp = true;
        s.valid = true;
        s.source = DynamicalSource::NoaaGfs;
        gfs.push_back(s);
    }

    const auto stitched = DynamicalBaseline::stitchSeries(power, gfs, 3600);
    // Hour 0: POWER (10 C); Hour 1: POWER (11 C); Hour 2: POWER (12 C);
    // Hour 3: within 3600s of POWER hour 2 -> skipped; Hour 6: GFS (26 C).
    assert(stitched.size() == 4);
    assert(stitched[0].source == DynamicalSource::NasaPower &&
           std::abs(stitched[0].tempC - 10.0) < 1e-6);
    assert(stitched[2].source == DynamicalSource::NasaPower &&
           std::abs(stitched[2].tempC - 12.0) < 1e-6);
    assert(stitched[3].source == DynamicalSource::NoaaGfs &&
           std::abs(stitched[3].tempC - 26.0) < 1e-6);

    // With tighter pad (1800s), hour 3 from GFS is also stitched.
    const auto stitchedTight =
        DynamicalBaseline::stitchSeries(power, gfs, 1800);
    assert(stitchedTight.size() == 5);
    assert(stitchedTight[3].source == DynamicalSource::NoaaGfs &&
           std::abs(stitchedTight[3].tempC - 23.0) < 1e-6);
}

void testSynopticAnomalyBiasImmunityAndVarianceReduction() {
    // Construct a 24-hour series where L1 has a +5.0 C static coarse-grid
    // elevation bias relative to true L0+L2, plus a correlated synoptic wave.
    std::vector<DynamicalSample> series;
    std::vector<double> l2Residuals;
    std::vector<double> l1Anoms;
    std::vector<double> l1BiasedRaw;
    std::vector<double> weights;

    for (int h = 0; h < 24; ++h) {
        const double wave = 3.5 * std::sin(h * 0.2617993878);
        DynamicalSample s;
        s.timestampSec = 1700000000LL + h * 3600LL;
        s.tempC = 15.0 + wave; // +5 C static bias above L0=10 C
        s.hasTemp = true;
        s.valid = true;
        series.push_back(s);

        l2Residuals.push_back(0.9 * wave + 0.15 * std::cos(h * 0.7));
        l1BiasedRaw.push_back(s.tempC - 10.0); // includes +5 C bias
        weights.push_back(1.0);
    }

    const DynamicalSeriesMeans means =
        DynamicalBaseline::computeSeriesMeans(series);
    assert(means.hasTemp);
    double meanAnom = 0.0;
    for (const auto &s : series) {
        double a = 0.0;
        assert(DynamicalBaseline::extractSynopticAnomaly(
            s, means, DynamicalVar::Temperature, a));
        l1Anoms.push_back(a);
        meanAnom += a;
    }
    // Extracted synoptic anomalies are strictly zero-mean.
    assert(std::abs(meanAnom / static_cast<double>(l1Anoms.size())) < 1e-12);

    const double rhoClean = MultiFidelityEstimator::fitSynopticAnomalyRho(
        l2Residuals, l1Anoms, weights);
    const double rhoFromBiased = MultiFidelityEstimator::fitSynopticAnomalyRho(
        l2Residuals, l1BiasedRaw, weights);
    assert(rhoClean > 0.7 && rhoClean <= 1.0);
    // Exact invariance to +5 C static grid-cell bias!
    assert(std::abs(rhoClean - rhoFromBiased) < 1e-12);

    // Residual variance drops by > 90% after subtracting rho * L1_anom.
    double varRaw = 0.0;
    double varRes = 0.0;
    for (size_t i = 0; i < l2Residuals.size(); ++i) {
        varRaw += l2Residuals[i] * l2Residuals[i];
        const double r = l2Residuals[i] - rhoClean * l1Anoms[i];
        varRes += r * r;
    }
    assert(varRes < 0.08 * varRaw);

    // Anti-correlated or insufficient samples -> rho = 0.
    std::vector<double> antiL1(l1Anoms.size());
    for (size_t i = 0; i < l1Anoms.size(); ++i) antiL1[i] = -l1Anoms[i];
    assert(MultiFidelityEstimator::fitSynopticAnomalyRho(l2Residuals, antiL1,
                                                         weights) == 0.0);
    assert(MultiFidelityEstimator::fitSynopticAnomalyRho(
               {1.0, 2.0, 3.0}, {1.0, 2.0, 3.0}, {1.0, 1.0, 1.0}) == 0.0);
}

void testOfflineAndEmptyFallback() {
    std::vector<DynamicalSample> series;
    assert(!DynamicalBaseline::parseBrightSkyJson(
        R"({"detail":"No sources match your criteria"})", series));
    assert(series.empty());
    assert(!DynamicalBaseline::parseBrightSkyJson("not-json", series));
    assert(!DynamicalBaseline::parseNasaPowerJson("not-json", 46.0, series));
    assert(!DynamicalBaseline::parseNoaaGfsCsv("garbage,header\n1,2\n", series));

    const std::string tmpDir =
        (std::filesystem::temp_directory_path() / "earth_test_dyn_offline")
            .string();
    std::filesystem::remove_all(tmpDir);
    DynamicalBaseline db(tmpDir);
    assert(db.maxDistMeters() == 50000);

    // Invalid coordinates or inverted range must gracefully return false.
    assert(!db.fetchHistoricalSeries(46.0438, 12.5310, 2000, 1000, series));
    assert(series.empty());

    // Invalid timestamp returns valid=false immediately.
    const DynamicalSample live = db.sampleLive(46.0438, 12.5310, -5);
    assert(!live.valid);
    double anom = 0.0;
    assert(!db.sampleLiveAnomaly(46.0438, 12.5310, -5,
                                 DynamicalVar::Temperature, anom));

    std::filesystem::remove_all(tmpDir);
}

} // namespace

int main() {
    testBrightSkyJsonParsingAndDistGate();
    testNasaPowerJsonBudoiaAndDenver();
    testNoaaGfsCsvParsingAnd3hInterpolation();
    testSeriesStitchingPriority();
    testSynopticAnomalyBiasImmunityAndVarianceReduction();
    testOfflineAndEmptyFallback();
    std::cout << "test_dynamical_baseline: ALL PASSED\n";
    return 0;
}
