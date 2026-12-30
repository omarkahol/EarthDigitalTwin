#include "kriging_pipeline.hpp"
#include "site_export.hpp"
#include "wind_vector_baseline.hpp"

#include <cassert>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <memory>
#include <string>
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

void testEvaluateSpatioTemporalLoocvMetrics() {
    const int64_t t0 = 1700000000;
    std::vector<KrigingSample> samples;
    for (int s = 0; s < 5; ++s) {
        const double lat = 46.0 + 0.06 * s;
        const double lon = 12.0 + 0.05 * (s % 3);
        for (int h = 0; h < 4; ++h) {
            const double val = 1.5 * std::sin(0.5 * s + 0.3 * h);
            samples.push_back({lat, lon, 150.0 + 20.0 * s, val, t0 + h * 3600,
                               "ST_" + std::to_string(s), 0.05});
        }
    }

    LocalKriging lk;
    check(!lk.evaluateSpatioTemporalLOOCV({}).valid,
          "Empty LOOCV evaluation must be invalid");
    check(!lk.evaluateSpatioTemporalLOOCV(
                 {samples[0], samples[1], samples[2]})
               .valid,
          "<4 sample LOOCV evaluation must be invalid");

    lk.build(samples, VariogramParams{}, ElevationPrior{false, 0.0, 0.0, false});
    const VariogramParams vp = lk.fitSpatioTemporalLOOCV(
        samples, LocalKriging::HyperparamPriors::forTemperature());
    lk.setVariogramParams(vp);

    const LoocvMetrics m = lk.evaluateSpatioTemporalLOOCV(samples);
    check(m.valid, "LOOCV metrics must be valid for 20 samples");
    check(m.nEval == 20, "LOOCV nEval must equal 20");
    check(std::isfinite(m.rmse) && m.rmse > 0.0, "LOOCV rmse must be > 0");
    check(std::isfinite(m.mae) && m.mae > 0.0 && m.mae <= m.rmse + 1e-9,
          "LOOCV mae must be in (0, rmse]");
    check(std::isfinite(m.bias), "LOOCV bias must be finite");
    check(m.ci95Coverage >= 0.5 && m.ci95Coverage <= 1.0,
          "LOOCV ci95Coverage must be well-calibrated");
    check(std::isfinite(m.meanZ2) && m.meanZ2 > 0.0 && m.meanZ2 < 5.0,
          "LOOCV meanZ2 must be finite and reasonable");

    std::cout << "[PASS] evaluateSpatioTemporalLOOCV metrics (n=" << m.nEval
              << ", rmse=" << m.rmse << ", cov=" << m.ci95Coverage << ")\n";
}

void testStationProvenanceAndQcRejectionAudit() {
    auto chelsa = std::make_shared<ChelsaBaseline>(".cache/baselines/cog");
    BaselineRefs refs{};
    refs.chelsa = chelsa;

    const int64_t ts = 1700000000;
    const double qLat = 46.05, qLon = 12.50, elev = 150.0;

    std::vector<DataPoint> pts;
    const double stnOffsets[4][2] = {
        {0.00, 0.00}, {0.05, 0.02}, {-0.04, 0.03}, {0.02, -0.05}};
    for (int s = 0; s < 4; ++s) {
        const double sLat = qLat + stnOffsets[s][0];
        const double sLon = qLon + stnOffsets[s][1];
        for (int h = 0; h < 4; ++h) {
            const int64_t t = ts + h * 3600;
            const double baseT =
                chelsa->sampleAtTimestamp(sLat, sLon, t, elev);
            pts.push_back({"T_" + std::to_string(s), sLat, sLon, elev,
                           baseT + 1.2 + 0.1 * h, t, 0.25, 2});
        }
    }
    // Inject a gross +25 C sensor fault at T_OUTLIER
    const double outBaseT =
        chelsa->sampleAtTimestamp(qLat + 0.01, qLon + 0.01, ts, elev);
    pts.push_back({"T_OUTLIER", qLat + 0.01, qLon + 0.01, elev,
                   outBaseT + 26.2, ts, 0.25, 0});

    const SpatioTemporalModel stm = fitSpatioTemporalVar(
        pts, WeatherVar::Temperature, BaselineMode::ChelsaTemp, refs, ts,
        nullptr, nullptr, qLat, qLon);

    check(stm.loocv.valid && stm.loocv.nEval == 16,
          "Temp LOOCV must evaluate all 16 kept samples");
    check(stm.qcRejections.size() == 1,
          "Exactly 1 synthetic outlier must be captured in qcRejections");
    check(stm.qcRejections[0].variable == "temp" &&
              stm.qcRejections[0].stationId == "T_OUTLIER" &&
              stm.qcRejections[0].reason == "spatial_mad_outlier",
          "QcRejectionRecord fields must match synthetic outlier");
    check(stm.stationAudit.size() == 5,
          "stationAudit must contain all 5 stations");

    bool foundOutlierAudit = false;
    for (const auto &st : stm.stationAudit) {
        check(st.variable == "temp", "Station audit variable must be temp");
        check(st.distanceKm >= 0.0, "Station distanceKm must be computed");
        if (st.stationId == "T_OUTLIER") {
            foundOutlierAudit = true;
            check(st.rawCount == 1 && st.keptCount == 0 &&
                      st.qcRejectedCount == 1,
                  "Outlier station audit counts must be 1/0/1");
        } else {
            check(st.rawCount == 4 && st.keptCount == 4 &&
                      st.qcRejectedCount == 0,
                  "Inlier station audit counts must be 4/4/0");
        }
    }
    check(foundOutlierAudit, "T_OUTLIER must appear in stationAudit");

    const std::string csvPath = "/tmp/test_loocv_audit_export.csv";
    const std::string auditPath = "/tmp/test_loocv_audit_export_audit.csv";
    UnifiedExportExtra extra{};
    extra.tempLoocv = stm.loocv;
    extra.auditStationsTotal = stm.stationAudit.size();
    extra.auditQcRejectedTotal = stm.qcRejections.size();
    UnifiedExportRow row{};
    row.timestampSec = ts;
    row.tempC = 10.0;
    check(exportUnifiedSiteCsv(csvPath, qLat, qLon, elev, 0.98, {}, false, true,
                               true, "baseline_only", 0.0, 0.0, 0.0, 0.0,
                               "Matern32", stm.vp.rangeKm,
                               stm.vp.timeRangeHours, stm.vp.nugget, stm.vp.sill,
                               {row}, "clear_sky", &extra),
          "exportUnifiedSiteCsv must succeed");
    check(earth::export_site::exportSiteAuditCsv(auditPath, stm.stationAudit,
                                                 stm.qcRejections),
          "exportSiteAuditCsv must succeed");

    {
        std::ifstream inCsv(csvPath);
        std::string content((std::istreambuf_iterator<char>(inCsv)),
                            std::istreambuf_iterator<char>());
        check(content.find("# temp_loocv_n=16") != std::string::npos,
              "Unified CSV must contain temp_loocv_n=16");
        check(content.find("# audit_stations_total=5, "
                           "audit_qc_rejected_total=1") != std::string::npos,
              "Unified CSV must contain audit totals");
    }
    {
        std::ifstream inAudit(auditPath);
        std::string content((std::istreambuf_iterator<char>(inAudit)),
                            std::istreambuf_iterator<char>());
        check(content.find("record_type,variable,station_id,timestamp_utc,"
                           "lat_deg,lon_deg,elev_m,distance_km,quality_tier,"
                           "raw_count,kept_count,qc_rejected_count,"
                           "residual_value,reason") != std::string::npos,
              "Audit CSV header must match exact specification");
        check(content.find("station,temp,T_OUTLIER") != std::string::npos,
              "Audit CSV must contain T_OUTLIER station row");
        check(content.find("qc_rejection,temp,T_OUTLIER") != std::string::npos,
              "Audit CSV must contain T_OUTLIER qc_rejection row");
        std::istringstream iss(content);
        std::string line;
        while (std::getline(iss, line)) {
            if (line.empty()) continue;
            const auto commas = std::count(line.begin(), line.end(), ',');
            check(commas == 13,
                  "Every audit CSV row must have exactly 14 columns (13 commas)");
        }
    }
    std::remove(csvPath.c_str());
    std::remove(auditPath.c_str());

    std::cout << "[PASS] StationProvenanceRecord & QcRejectionRecord audit + CSV export\n";
}

} // namespace

int main() {
    testHumiditySymmetryAndQc();
    testPrecipHurdlePipelineAndZeroStationConsistency();
    testWindLogRatioCalibrationAndCalmCi();
    testRareEventPreservation();
    testEvaluateSpatioTemporalLoocvMetrics();
    testStationProvenanceAndQcRejectionAudit();
    std::cout << "ALL KRIGING PIPELINE TESTS PASSED!\n";
    return 0;
}
