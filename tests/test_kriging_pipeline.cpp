#include "kriging_pipeline.hpp"
#include "wind_vector_baseline.hpp"

#include <cassert>
#include <cmath>
#include <iostream>
#include <memory>
#include <vector>

namespace {

void check(bool cond, const char *msg) {
    if (!cond) {
        std::cerr << "[FAIL] " << msg << '\n';
        std::abort();
    }
}

void testHumiditySymmetryAndQc() {
    auto chelsa = std::make_shared<ChelsaBaseline>(".cache/baselines/cog");
    auto humidity =
        std::make_shared<HumidityBaseline>(".cache/baselines/cog", chelsa);
    BaselineRefs refs{};
    refs.chelsa = chelsa;
    refs.humidity = humidity;

    const int64_t ts = 1700000000;
    const double lat = 46.03, lon = 12.53, elev = 120.0;
    const double baseTd =
        humidity->sampleDewPointCAtTimestamp(lat, lon, ts, elev);

    std::vector<DataPoint> pts;
    const double offsets[8][2] = {
        {0.00, 0.00},  {0.05, 0.05},  {-0.05, 0.05}, {0.05, -0.05},
        {-0.05, -0.05}, {0.08, 0.00}, {-0.08, 0.00}, {0.00, 0.08},
    };
    for (int i = 0; i < 8; ++i) {
        const double pLat = lat + offsets[i][0];
        const double pLon = lon + offsets[i][1];
        const double td =
            humidity->sampleDewPointCAtTimestamp(pLat, pLon, ts, elev) + 2.0;
        pts.push_back({"H_" + std::to_string(i), pLat, pLon, elev, td, ts, 0.36,
                       2});
    }
    // Add one gross outlier (+25 C Td spike)
    pts.push_back({"H_OUTLIER", lat + 0.01, lon + 0.01, elev, baseTd + 27.0, ts,
                   0.36, 0});

    const auto stm =
        fitSpatioTemporalVar(pts, WeatherVar::Humidity, BaselineMode::HumidityRh,
                             refs, ts, nullptr, nullptr);
    check(stm.hasSensors(), "Humidity SpatioTemporalModel must have sensors");
    // Outlier should have been rejected by applySpatialMadQc
    check(stm.samples.size() == 8, "Humidity outlier should be rejected");

    std::vector<KrigingSample> winBuf;
    const KrigingResult res =
        stm.queryAt(lat, lon, elev, ts, 8 * 3600, winBuf, 0.0);
    check(res.valid, "Humidity queryAt must be valid");
    check(std::abs(res.mean - 2.0) < 0.25,
          "Humidity residual mean must match +2.0 C without baseline bias");
    std::cout << "[PASS] Humidity detrend/reconstruct symmetry & MAD QC\n";
}

void testPrecipHurdlePipelineAndZeroStationConsistency() {
    auto precip = std::make_shared<PrecipBaseline>(".cache/baselines/cog");
    BaselineRefs refs{};
    refs.precip = precip;

    const int64_t ts = 1700000000;
    const double lat = 46.0, lon = 12.5, elev = 100.0;

    // 1. Zero-station consistency: stdDev == 0 AND ci95Low == ci95High == mean
    {
        SpatioTemporalModel emptyStm = fitSpatioTemporalVar(
            {}, WeatherVar::Precip, BaselineMode::Precipitation, refs, ts);
        check(!emptyStm.hasSensors(), "Empty precip model has no sensors");
        std::vector<KrigingSample> winBuf;
        int nStn = -1;
        double nearKm = 0.0;
        const PrecipReconstruction r = emptyStm.queryPrecipAt(
            lat, lon, elev, ts, precip.get(), winBuf, &nStn, &nearKm);
        check(r.valid, "Empty precip query must be valid");
        check(nStn == 0 && nearKm < 0.0, "Empty precip must report 0 stations");
        check(r.stdDevMmH == 0.0, "0-station precipStdMmH must be 0.0");
        check(r.ci95LowMmH == r.expectedMmH &&
                  r.ci95HighMmH == r.expectedMmH,
              "0-station precipCi95Low/High must equal expectedMmH");
    }

    // 2. Mixed dry + wet stations: occModel gets binary residuals, rateModel
    //    gets wet-only samples, occVp is fitted with forPrecipOccurrence priors.
    std::vector<DataPoint> pts;
    for (int i = 0; i < 16; ++i) {
        const double pLat = lat + (i % 4) * 0.08;
        const double pLon = lon + (i / 4) * 0.08;
        const double rate = (i < 10) ? 0.0 : (2.0 + 0.5 * (i - 10));
        pts.push_back({"P_" + std::to_string(i), pLat, pLon, elev, rate,
                       ts + (i % 3) * 1800, 0.1, 2});
    }
    const SpatioTemporalModel stm = fitSpatioTemporalVar(
        pts, WeatherVar::Precip, BaselineMode::Precipitation, refs, ts);
    check(stm.hasSensors(), "Mixed precip model must have sensors");
    check(stm.precipOccSamples.size() == 16,
          "precipOccSamples must include all 16 stations");
    check(stm.samples.size() == 6,
          "precip rate samples must include only the 6 wet stations");
    check(stm.precipOccVp.kernel == KernelType::Exponential &&
              stm.precipOccVp.sill <= 0.25 + 1e-9,
          "precipOccVp must use/fit occurrence priors (sill <= 0.25)");

    std::vector<KrigingSample> winBuf;
    int nStn = 0;
    const PrecipReconstruction r = stm.queryPrecipAt(
        lat + 0.12, lon + 0.12, elev, ts, precip.get(), winBuf, &nStn);
    check(r.valid && nStn > 0, "Mixed precip query must succeed");
    check(std::isfinite(r.expectedMmH) && r.expectedMmH >= 0.0,
          "Mixed precip expectedMmH must be finite & non-negative");
    check(r.ci95LowMmH <= r.expectedMmH && r.ci95HighMmH >= r.ci95LowMmH,
          "Mixed precip CI95 bounds must be ordered");

    // 3. All-dry stations: hasSensors() == true, wet samples empty, clean output
    std::vector<DataPoint> dryPts;
    for (int i = 0; i < 12; ++i) {
        dryPts.push_back({"PD_" + std::to_string(i), lat + (i % 3) * 0.05,
                          lon + (i / 3) * 0.05, elev, 0.0, ts, 0.1, 2});
    }
    const SpatioTemporalModel dryStm = fitSpatioTemporalVar(
        dryPts, WeatherVar::Precip, BaselineMode::Precipitation, refs, ts);
    check(dryStm.hasSensors(), "All-dry precip model still has occ sensors");
    check(dryStm.samples.empty(), "All-dry precip has 0 wet samples");
    const PrecipReconstruction rDry =
        dryStm.queryPrecipAt(lat, lon, elev, ts, precip.get(), winBuf);
    check(rDry.valid && rDry.pop < 0.15 && rDry.expectedMmH < 0.15,
          "All-dry precip query must yield low PoP and low expectedMmH");

    std::cout << "[PASS] Precip hurdle pipeline & 0-station consistency\n";
}

void testWindLogRatioCalibrationAndCalmCi() {
    check(WindBaseline::kLogRatioEpsMs == 0.5,
          "WindBaseline::kLogRatioEpsMs must be 0.5");

    // Exact round-trip for calm (0.0 m/s) and Bora gust (35.0 m/s)
    for (double v : {0.0, 0.9, 5.0, 35.0}) {
        const double r = WindBaseline::toLogRatio(v, 3.0);
        const auto rec = WindBaseline::fromLogRatio(r, 0.0, 3.0, 3.0, false);
        check(std::abs(rec.mean - v) < 1e-9,
              "Wind log-ratio zero-std round-trip must be exact");
    }

    // HyperparamPriors::forWind() bounds prevent calm-wind CI95 explosion
    const auto wp = LocalKriging::HyperparamPriors::forWind();
    check(wp.maxSill > 0.0 && wp.maxSill <= 0.45,
          "forWind() must cap maxSill <= 0.45");
    check(wp.minRangeKm >= 30.0, "forWind() must set minRangeKm >= 30 km");

    // Worst-case calm wind (~0.9 m/s mean) at maxSill (s = sqrt(0.40) ~ 0.632):
    // CI95High must stay reasonable (< 4.5 m/s, never 12.0 m/s).
    const double sMax = std::sqrt(wp.maxSill);
    const auto calmWorst =
        WindBaseline::fromLogRatio(-0.8, sMax, 2.0, 2.0, false);
    check(calmWorst.ci95High < 4.5,
          "Calm wind CI95High must not explode to 12 m/s");
    std::cout << "[PASS] Wind log-ratio 0.5 m/s offset & calm CI95 bounds\n";
}

void testRareEventPreservation() {
    const int64_t ts = 1700000000;

    // 1. 50 mm/h official convective cell without L1 radar/NWP (l1Support=-1)
    {
        std::vector<PrecipObservation> obs;
        const double off[5][2] = {
            {0.05, 0.0}, {-0.05, 0.0}, {0.0, 0.05}, {0.0, -0.05}, {0.03, 0.03}};
        for (int i = 0; i < 5; ++i) {
            obs.push_back({46.0 + off[i][0], 12.0 + off[i][1], 100.0, 0.0, ts,
                           "DRY_" + std::to_string(i), 0.1, true, false, -1.0});
        }
        obs.push_back(
            {46.0, 12.0, 100.0, 50.0, ts, "STORM_50", 0.1, true, false, -1.0});
        const PrecipQcStats st = filterPrecipOutliers(obs, 1.0);
        check(st.stuckWetRejected == 0 && obs.size() == 6,
              "50 mm/h official convective cell without L1 must be preserved");
    }

    // 2. 35 m/s Bora gust next to sheltered 3 m/s valley stations
    {
        std::vector<KrigingSample> windSamples;
        for (int i = 0; i < 6; ++i) {
            windSamples.push_back({45.6 + i * 0.04, 13.8, 50.0,
                                   WindBaseline::toLogRatio(3.0, 3.0), ts,
                                   "VAL_" + std::to_string(i), 0.1});
        }
        windSamples.push_back({45.7, 13.82, 200.0,
                               WindBaseline::toLogRatio(35.0, 3.0), ts, "BORA_35",
                               0.1});
        const size_t rej =
            applySpatialMadQc(windSamples, BaselineMode::WindLogRatio);
        check(rej == 0 && windSamples.size() == 7,
              "35 m/s Bora gust must survive WindLogRatio MAD QC");
    }

    // 3. 955 hPa deep cyclone core amidst 965 hPa neighbors
    {
        std::vector<PressureObsInput> pObs;
        for (int i = 0; i < 6; ++i) {
            pObs.push_back({ "P_" + std::to_string(i), 55.0 + i * 0.2, -5.0,
                             20.0, 965.0, 8.0, 85.0, ts, 0.0, 0.0, 2,
                             PressureRef::Mslp });
        }
        pObs.push_back({"CORE_955", 55.5, -4.9, 20.0, 955.0, 8.0, 90.0, ts,
                        0.0, 0.0, 2, PressureRef::Mslp});
        size_t rej = 0;
        const auto pSamps =
            PressureBaseline::prepareKrigingSamples(pObs, ts, &rej);
        check(rej == 0 && pSamps.size() == 7,
              "955 hPa deep cyclone core must survive Pressure QC");
    }

    // 4. -18 degC cold-air pool amidst -9 degC surrounding ridges
    {
        std::vector<KrigingSample> tSamples;
        for (int i = 0; i < 6; ++i) {
            tSamples.push_back({46.2 + i * 0.05, 11.5, 1200.0, -2.0, ts,
                                "RIDGE_" + std::to_string(i), 0.1});
        }
        // Cold pool anomaly: -11 C relative to ridges (-9 C - 2 C -> -18 C)
        tSamples.push_back({46.3, 11.52, 600.0, -11.0, ts, "COLD_POOL", 0.1});
        const size_t rej =
            applySpatialMadQc(tSamples, BaselineMode::ChelsaTemp);
        check(rej == 0 && tSamples.size() == 7,
              "-18 degC cold-air pool must survive ChelsaTemp MAD QC");
    }

    std::cout << "[PASS] Rare-event preservation (50 mm/h, 35 m/s, 955 hPa, -18 C)\n";
}

} // namespace

int main() {
    testHumiditySymmetryAndQc();
    testPrecipHurdlePipelineAndZeroStationConsistency();
    testWindLogRatioCalibrationAndCalmCi();
    testRareEventPreservation();
    std::cout << "ALL KRIGING PIPELINE TESTS PASSED!\n";
    return 0;
}
