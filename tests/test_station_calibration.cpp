#include "kriging.hpp"
#include "station_calibration.hpp"
#include "wind_baseline.hpp"

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <random>
#include <string>
#include <unordered_map>
#include <vector>

namespace {

void check(bool cond, const char *msg) {
    if (!cond) {
        std::cerr << "[FAIL] " << msg << '\n';
        std::abort();
    }
}

void testBiasedThermometerAndEffectiveWeightOrdering() {
    std::mt19937_64 rng(42ULL);
    std::normal_distribution<double> cleanNoise(0.0, 0.35);
    std::normal_distribution<double> noisyNoise(0.0, 2.40);

    const int64_t t0 = 1700000000;
    const double baseLat = 46.05, baseLon = 12.50;
    const double offsets[6][2] = {
        {0.00, 0.00},  {0.05, 0.04},  {-0.04, 0.05},
        {0.04, -0.05}, {-0.05, -0.04}, {0.02, 0.02},
    };

    std::vector<KrigingSample> samples;
    std::unordered_map<std::string, uint8_t> tiers;

    // 4 clean OfficialNMHS stations, 1 biased OfficialNMHS (+3.0 C), 1 noisy CitizenIoT
    for (int s = 0; s < 6; ++s) {
        const std::string id =
            (s == 4) ? "T_BIASED" : ((s == 5) ? "T_NOISY_IOT" : "T_CLEAN_" + std::to_string(s));
        const uint8_t tier = (s == 5) ? 0 : 2;
        tiers[id] = tier;
        const double priorVar = (tier == 0) ? 6.25 : 0.25;

        for (int h = 0; h < 72; ++h) { // 3 days hourly
            const int64_t ts = t0 + h * 3600;
            const double lat = baseLat + offsets[s][0];
            const double lon = baseLon + offsets[s][1];
            const double trueField = 1.5 * std::sin(2.0 * 3.14159265 * h / 24.0);
            double val = trueField;
            if (s == 4) {
                val += 3.0 + cleanNoise(rng);
            } else if (s == 5) {
                val += noisyNoise(rng);
            } else {
                val += cleanNoise(rng);
            }
            samples.push_back({lat, lon, 150.0, val, ts, id, priorVar});
        }
    }

    // Evaluate LOOCV RMSE before calibration
    LocalKriging lkBefore;
    VariogramParams vp{};
    vp.rangeKm = 120.0;
    vp.timeRangeHours = 8.0;
    vp.sill = 2.0;
    vp.nugget = 0.25;
    lkBefore.build(samples, vp, ElevationPrior{false, 0.0, 0.0, false});
    const LoocvMetrics mBefore = lkBefore.evaluateSpatioTemporalLOOCV(samples);
    check(mBefore.valid, "Pre-calibration LOOCV must be valid");

    const auto cfg = StationCalibrationConfig::forTemperature();
    auto summary = applyStationBiasAndReliability(samples, tiers, cfg, 0.10);
    check(summary.anyCalibrated && summary.calibratedStationCount == 6,
          "All 6 stations must be calibrated");

    const auto &stBiased = summary.byStation.at("T_BIASED");
    std::cout << "[INFO] T_BIASED: rawBias=" << stBiased.rawBias
              << ", learnedBias=" << stBiased.learnedBias
              << ", lambda=" << stBiased.biasShrinkage
              << ", nEff=" << stBiased.effectiveN
              << ", empStd=" << stBiased.empiricalNoiseStd << '\n';
    check(stBiased.biasApplied, "Biased thermometer must have biasApplied=true");
    check(stBiased.learnedBias > 2.2 && stBiased.learnedBias < 3.4,
          "Biased thermometer (+3 C over 3d) must recover shrunk bias in (2.2, 3.4) C");
    check(stBiased.losoSampleCount == 72, "Biased thermometer LOSO count must be 72");

    const auto &stClean = summary.byStation.at("T_CLEAN_0");
    const auto &stNoisy = summary.byStation.at("T_NOISY_IOT");
    check(std::abs(stClean.learnedBias) < 0.35,
          "Clean thermometer learnedBias must stay near 0");
    check(stNoisy.empiricalNoiseStd > stClean.empiricalNoiseStd * 2.5,
          "Noisy CitizenIoT station must have much larger empiricalNoiseStd");
    check(stNoisy.effectiveWeight < stClean.effectiveWeight * 0.35,
          "Noisy CitizenIoT effectiveWeight must be much lower than OfficialNMHS");

    // Tightened nugget prior + LOOCV after calibration
    const auto basePriors = LocalKriging::HyperparamPriors::forTemperature();
    const auto tightPriors =
        tightenNuggetPriorForHeteroscedasticNoise(basePriors, summary);
    check(tightPriors.minNugget < basePriors.minNugget &&
              tightPriors.nuggetMean < basePriors.nuggetMean,
          "Tightened nugget prior must reduce minNugget and nuggetMean");

    LocalKriging lkAfter;
    lkAfter.build(samples, vp, ElevationPrior{false, 0.0, 0.0, false});
    const VariogramParams vpAfter =
        lkAfter.fitSpatioTemporalLOOCV(samples, tightPriors);
    lkAfter.setVariogramParams(vpAfter);
    const LoocvMetrics mAfter = lkAfter.evaluateSpatioTemporalLOOCV(samples);
    check(mAfter.valid, "Post-calibration LOOCV must be valid");
    check(mAfter.rmse < mBefore.rmse * 0.85,
          "Station bias calibration must materially reduce LOOCV RMSE");
    check(mAfter.ci95Coverage >= 0.91 && mAfter.ci95Coverage <= 0.98,
          "Post-calibration LOOCV 95% CI coverage must remain calibrated");

    std::cout << "[PASS] Biased thermometer shrinkage & CitizenIoT weighting "
                 "(bias="
              << stBiased.learnedBias << " C, rmse " << mBefore.rmse << " -> "
              << mAfter.rmse << ", cov=" << mAfter.ci95Coverage
              << ", wIoT=" << stNoisy.effectiveWeight << ")\n";
}

void testBiasedAnemometerLogRatioShrinkage() {
    std::mt19937_64 rng(123ULL);
    std::normal_distribution<double> noise(0.0, 0.12);
    const int64_t t0 = 1700000000;
    const double baseLat = 45.65, baseLon = 13.78;
    const double offsets[5][2] = {
        {0.00, 0.00}, {0.04, 0.03}, {-0.03, 0.04}, {0.03, -0.04}, {-0.02, -0.02},
    };

    std::vector<KrigingSample> samples;
    std::unordered_map<std::string, uint8_t> tiers;
    // Station 4 is a chronically over-reading anemometer (+0.65 in log-ratio ~ 1.9x speed)
    for (int s = 0; s < 5; ++s) {
        const std::string id = (s == 4) ? "W_BIASED" : "W_REF_" + std::to_string(s);
        tiers[id] = 2;
        for (int h = 0; h < 72; ++h) {
            const int64_t ts = t0 + h * 3600;
            const double trueLogR = 0.25 * std::cos(2.0 * 3.14159265 * h / 24.0);
            const double val = trueLogR + ((s == 4) ? 0.65 : 0.0) + noise(rng);
            samples.push_back({baseLat + offsets[s][0], baseLon + offsets[s][1],
                               80.0, val, ts, id, 0.04});
        }
    }

    const auto cfg = StationCalibrationConfig::forWindLogRatio();
    const auto summary = applyStationBiasAndReliability(samples, tiers, cfg, 0.03);
    const auto &st = summary.byStation.at("W_BIASED");
    check(st.biasApplied, "Biased anemometer must have biasApplied=true");
    check(st.learnedBias > 0.45 && st.learnedBias < 0.72,
          "Biased anemometer (+0.65 log-ratio) must recover shrunk bias in (0.45, 0.72)");
    std::cout << "[PASS] Biased anemometer log-ratio shrinkage (learnedBias="
              << st.learnedBias << ")\n";
}

void testSparseStationShrinksToPrior() {
    const int64_t t0 = 1700000000;
    std::vector<KrigingSample> samples;
    std::unordered_map<std::string, uint8_t> tiers;
    const double offsets[4][2] = {
        {0.00, 0.00}, {0.04, 0.02}, {-0.03, 0.03}, {0.01, -0.02},
    };
    for (int s = 0; s < 3; ++s) {
        const std::string id = "REF_" + std::to_string(s);
        tiers[id] = 2;
        for (int h = 0; h < 24; ++h) {
            samples.push_back({46.0 + offsets[s][0], 12.0 + offsets[s][1], 100.0,
                               0.0, t0 + h * 3600, id, 0.25});
        }
    }
    // Sparse station with only n=2 observations showing +4.0 C offset
    tiers["SPARSE_STN"] = 2;
    samples.push_back({46.0 + offsets[3][0], 12.0 + offsets[3][1], 100.0, 4.0,
                       t0, "SPARSE_STN", 0.25});
    samples.push_back({46.0 + offsets[3][0], 12.0 + offsets[3][1], 100.0, 4.0,
                       t0 + 3600, "SPARSE_STN", 0.25});

    const auto cfg = StationCalibrationConfig::forTemperature();
    const auto summary = applyStationBiasAndReliability(samples, tiers, cfg, 0.10);
    const auto &st = summary.byStation.at("SPARSE_STN");
    check(!st.biasApplied && st.learnedBias == 0.0,
          "Sparse station (n=2) must NOT have bias subtracted");
    // Noise std must stay close to QualityTier prior (0.5 C)
    check(std::abs(st.empiricalNoiseStd - st.priorNoiseStd) < 0.25,
          "Sparse station empiricalNoiseStd must shrink tightly toward QualityTier prior");
    // Values must remain untouched
    check(std::abs(samples.back().value - 4.0) < 1e-9,
          "Sparse station observation value must not be altered");
    std::cout << "[PASS] Sparse station (n=2) shrinks to QualityTier prior\n";
}

void testRareExtremeEventsNeverClipped() {
    const int64_t t0 = 1700000000;
    const double offsets[4][2] = {
        {0.00, 0.00}, {0.04, 0.03}, {-0.03, 0.04}, {0.02, -0.03},
    };

    // 1. 35 m/s Bora gust embedded in a 3-day normal wind series
    {
        std::vector<KrigingSample> samples;
        std::unordered_map<std::string, uint8_t> tiers;
        const double normalR =
            std::log((3.0 + WindBaseline::kLogRatioEpsMs) /
                     (3.0 + WindBaseline::kLogRatioEpsMs));
        const double gustR =
            std::log((35.0 + WindBaseline::kLogRatioEpsMs) /
                     (3.0 + WindBaseline::kLogRatioEpsMs));
        size_t gustIdx = 0;
        for (int s = 0; s < 4; ++s) {
            const std::string id = "W_" + std::to_string(s);
            tiers[id] = 2;
            for (int h = 0; h < 72; ++h) {
                const bool isGust = (s == 3 && h == 36);
                if (isGust) gustIdx = samples.size();
                samples.push_back({45.65 + offsets[s][0], 13.78 + offsets[s][1],
                                   100.0, isGust ? gustR : normalR,
                                   t0 + h * 3600, id, 0.04});
            }
        }
        const auto summary = applyStationBiasAndReliability(
            samples, tiers, StationCalibrationConfig::forWindLogRatio(), 0.03);
        check(std::abs(samples[gustIdx].value - gustR) < 0.05,
              "35 m/s Bora gust must NOT be clipped by station calibration");
        check(summary.byStation.at("W_3").empiricalNoiseStd < 0.35,
              "Single 35 m/s gust must NOT blow up station empiricalNoiseStd");
    }

    // 2. -18 C cold-air pool (-11 C anomaly) embedded in 3-day temp series
    {
        std::vector<KrigingSample> samples;
        std::unordered_map<std::string, uint8_t> tiers;
        size_t coldIdx = 0;
        for (int s = 0; s < 4; ++s) {
            const std::string id = "T_" + std::to_string(s);
            tiers[id] = 2;
            for (int h = 0; h < 72; ++h) {
                const bool isCold = (s == 3 && h == 40);
                if (isCold) coldIdx = samples.size();
                samples.push_back({46.2 + offsets[s][0], 11.5 + offsets[s][1],
                                   800.0, isCold ? -11.0 : -1.0,
                                   t0 + h * 3600, id, 0.25});
            }
        }
        applyStationBiasAndReliability(
            samples, tiers, StationCalibrationConfig::forTemperature(), 0.10);
        check(std::abs(samples[coldIdx].value - (-11.0)) < 0.1,
              "-18 C cold-air pool must NOT be clipped by station calibration");
    }

    // 3. 955 hPa deep cyclone core (-58 hPa anomaly) embedded in 3-day MSLP series
    {
        std::vector<KrigingSample> samples;
        std::unordered_map<std::string, uint8_t> tiers;
        size_t coreIdx = 0;
        for (int s = 0; s < 4; ++s) {
            const std::string id = "P_" + std::to_string(s);
            tiers[id] = 2;
            for (int h = 0; h < 72; ++h) {
                const bool isCore = (s == 3 && h == 30);
                if (isCore) coreIdx = samples.size();
                samples.push_back({55.0 + offsets[s][0], -5.0 + offsets[s][1],
                                   20.0, isCore ? -58.0 : -45.0,
                                   t0 + h * 3600, id, 0.16});
            }
        }
        applyStationBiasAndReliability(
            samples, tiers, StationCalibrationConfig::forPressureMslp(), 0.10);
        check(std::abs(samples[coreIdx].value - (-58.0)) < 0.2,
              "955 hPa cyclone core must NOT be clipped by station calibration");
    }

    // 4. 50 mm/h convective cell embedded in wet precip log-rate series
    {
        std::vector<KrigingSample> samples;
        std::unordered_map<std::string, uint8_t> tiers;
        const double stormLogR = std::log((50.0 + 0.2) / (1.5 + 0.2));
        const double normalLogR = std::log((1.5 + 0.2) / (1.5 + 0.2));
        size_t stormIdx = 0;
        for (int s = 0; s < 4; ++s) {
            const std::string id = "R_" + std::to_string(s);
            tiers[id] = 2;
            for (int h = 0; h < 24; ++h) {
                const bool isStorm = (s == 3 && h == 12);
                if (isStorm) stormIdx = samples.size();
                samples.push_back({46.0 + offsets[s][0], 12.0 + offsets[s][1],
                                   100.0, isStorm ? stormLogR : normalLogR,
                                   t0 + h * 3600, id, 0.15});
            }
        }
        applyStationBiasAndReliability(
            samples, tiers, StationCalibrationConfig::forPrecipLogRate(), 0.05);
        check(std::abs(samples[stormIdx].value - stormLogR) < 0.05,
              "50 mm/h convective cell must NOT be clipped by station calibration");
    }

    std::cout << "[PASS] Rare-event non-clipping (50 mm/h, 35 m/s, 955 hPa, -18 C)\n";
}

} // namespace

int main() {
    testBiasedThermometerAndEffectiveWeightOrdering();
    testBiasedAnemometerLogRatioShrinkage();
    testSparseStationShrinksToPrior();
    testRareExtremeEventsNeverClipped();
    std::cout << "ALL STATION CALIBRATION TESTS PASSED!\n";
    return 0;
}
