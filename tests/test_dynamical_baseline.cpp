#include "dynamical_baseline.hpp"
#include "multifidelity.hpp"

#include <cassert>
#include <cmath>
#include <filesystem>
#include <iostream>
#include <vector>

namespace {

void testBrightSkyJsonParsing() {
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

    std::vector<DynamicalSample> series;
    double minDistKm = -1.0;
    assert(DynamicalBaseline::parseBrightSkyJson(json, series, &minDistKm));
    assert(series.size() == 2);
    assert(std::abs(minDistKm - 177.501) < 1e-3);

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
    // 10.8 km/h -> 3.0 m/s
    assert(series[1].hasWind && std::abs(series[1].windMs - 3.0) < 1e-6);
    assert(!series[1].hasPrecip);
}

void testInterpolation() {
    const std::string json = R"({
        "weather": [
            {
                "timestamp": "2026-12-20T00:00:00+00:00",
                "temperature": 2.0,
                "dew_point": 0.0,
                "wind_speed": 7.2,
                "pressure_msl": 1000.0,
                "precipitation": 0.0
            },
            {
                "timestamp": "2026-12-20T01:00:00+00:00",
                "temperature": 4.0,
                "dew_point": 2.0,
                "wind_speed": 14.4,
                "pressure_msl": 1002.0,
                "precipitation": 1.0
            }
        ]
    })";

    std::vector<DynamicalSample> series;
    assert(DynamicalBaseline::parseBrightSkyJson(json, series));
    assert(series.size() == 2);

    const int64_t tMid = (series[0].timestampSec + series[1].timestampSec) / 2;
    const DynamicalSample mid =
        DynamicalBaseline::interpolateSeries(series, tMid);
    assert(mid.valid);
    assert(mid.hasTemp && std::abs(mid.tempC - 3.0) < 1e-6);
    assert(mid.hasDewPoint && std::abs(mid.dewPointC - 1.0) < 1e-6);
    assert(mid.hasWind && std::abs(mid.windMs - 3.0) < 1e-6);
    assert(mid.hasPressure && std::abs(mid.pressureMslpHpa - 1001.0) < 1e-6);
    assert(mid.hasPrecip && std::abs(mid.precipMmH - 0.5) < 1e-6);

    // Far out-of-range timestamp -> valid = false
    const DynamicalSample farFuture =
        DynamicalBaseline::interpolateSeries(series, tMid + 10 * 3600);
    assert(!farFuture.valid);
}

void testOfflineAndEmptyFallback() {
    std::vector<DynamicalSample> series;
    assert(!DynamicalBaseline::parseBrightSkyJson(
        R"({"detail":"No sources match your criteria"})", series));
    assert(series.empty());

    assert(!DynamicalBaseline::parseBrightSkyJson("not-json", series));

    const std::string tmpDir =
        (std::filesystem::temp_directory_path() / "earth_test_dyn_offline")
            .string();
    std::filesystem::remove_all(tmpDir);
    DynamicalBaseline db(tmpDir, 250000);

    // Invalid coordinates or inverted range must gracefully return false.
    assert(!db.fetchHistoricalSeries(46.0438, 12.5310, 2000, 1000, series));
    assert(series.empty());

    // Non-blocking sampleLive on uncached timestamp returns valid=false
    // immediately (or valid=true if background completed, never crashes).
    const DynamicalSample live = db.sampleLive(46.0438, 12.5310, -5);
    assert(!live.valid);

    std::filesystem::remove_all(tmpDir);
}

void testMultiFidelityVarianceReduction() {
    // Synthetic L0 climatology, correlated L1 dynamical anomalies, and L2
    // station anomalies: verify fitEmpiricalRho > 0 and L1 prior reduces
    // residual variance of (L2 - rho * L1).
    const std::vector<double> l2Anom = {2.1, -1.8, 3.0, -2.5, 1.4,
                                        -0.9, 2.7, -3.1, 1.9, -1.2};
    const std::vector<double> l1Anom = {1.9, -1.5, 2.8, -2.2, 1.2,
                                        -0.8, 2.4, -2.9, 1.7, -1.0};
    const std::vector<double> l1Weights(l2Anom.size(), 1.0);

    const double rho =
        MultiFidelityEstimator::fitEmpiricalRho(l2Anom, l1Anom, l1Weights);
    assert(rho > 0.5);

    double varRaw = 0.0;
    double varRes = 0.0;
    for (size_t i = 0; i < l2Anom.size(); ++i) {
        varRaw += l2Anom[i] * l2Anom[i];
        const double r = l2Anom[i] - rho * l1Anom[i];
        varRes += r * r;
    }
    assert(varRes < 0.1 * varRaw);

    MidFidelitySample l1Sample;
    l1Sample.value = 12.0; // L0=10.0 + L1_anom=2.0
    l1Sample.stdDev = 0.8;
    l1Sample.weight = 1.0;
    l1Sample.valid = true;

    KrigingResult l2Res;
    l2Res.mean = 0.1;
    l2Res.stdDev = 0.4;
    l2Res.valid = true;

    const KrigingResult combined =
        MultiFidelityEstimator::combine(10.0, l1Sample, rho, l2Res);
    assert(combined.valid);
    assert(combined.mean > 11.5 && combined.mean < 12.5);
    assert(combined.stdDev > 0.4);
}

} // namespace

int main() {
    testBrightSkyJsonParsing();
    testInterpolation();
    testOfflineAndEmptyFallback();
    testMultiFidelityVarianceReduction();
    std::cout << "test_dynamical_baseline: ALL PASSED\n";
    return 0;
}
