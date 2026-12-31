#pragma once

#include "kriging.hpp"
#include "station_provider.hpp"

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

// Configuration for Empirical Bayes / James-Stein per-station persistent bias
// and empirical noise variance estimation from Leave-One-Station-Out (LOSO)
// cross-station residuals.
struct StationCalibrationConfig {
    double spatialRangeKm{120.0};
    double timeRangeHours{6.0};
    double priorSill{4.0};
    double maxNeighborRadiusKm{250.0};
    double maxTimeWindowHours{3.0};
    int maxRefNeighbors{8};
    int minOtherStations{2};
    int minSamplesForBias{4};
    double minSpanHoursForBias{6.0};

    // Indexed by QualityTier (0=CitizenIoT, 1=OfficialAviation,
    // 2=OfficialNMHS, 3=ReferencePyranometer), in detrended residual units.
    double tierBiasPriorStd[4]{2.0, 0.8, 0.5, 0.25};
    double tierNoisePriorStd[4]{2.5, 0.8, 0.5, 0.3};
    double tierPriorNu0[4]{4.0, 6.0, 8.0, 10.0};

    double huberClipZ{3.5};
    double maxBiasPriorMult{8.0};
    bool subtractBias{true};
    bool updateNoiseVar{true};

    static StationCalibrationConfig forTemperature();
    static StationCalibrationConfig forSolarKt();
    static StationCalibrationConfig forWindLogRatio();
    static StationCalibrationConfig forPressureMslp();
    static StationCalibrationConfig forHumidityTd();
    static StationCalibrationConfig forPrecipLogRate();
};

struct StationCalibrationStats {
    std::string stationKey;
    int qualityTier{2};
    int totalSamples{0};
    int losoSampleCount{0};
    double effectiveN{0.0};
    double rawBias{0.0};
    double learnedBias{0.0};
    double biasShrinkage{0.0};
    double priorNoiseStd{0.5};
    double empiricalNoiseStd{0.5};
    double effectiveWeight{1.0};
    bool biasApplied{false};
};

struct StationCalibrationSummary {
    std::unordered_map<std::string, StationCalibrationStats> byStation;
    int calibratedStationCount{0};
    int totalLosoSamples{0};
    bool anyCalibrated{false};
};

// Canonical station lookup key matching kriging_pipeline audit provenance.
std::string stationCalibrationKey(const std::string &stationId, double latDeg,
                                  double lonDeg);

// Estimates per-station persistent residual bias and empirical noise variance
// via Leave-One-Station-Out (LOSO) cross-station residuals, shrinks both toward
// QualityTier priors using effective independent sample count n_eff, subtracts
// shrunk bias from `samples[i].value` (preserving rare single-event extremes),
// and updates per-observation `samples[i].noiseVar` (preserving any higher
// Spatial-MAD Huber inflation).
StationCalibrationSummary applyStationBiasAndReliability(
    std::vector<KrigingSample> &samples,
    const std::unordered_map<std::string, uint8_t> &stationQualityTiers,
    const StationCalibrationConfig &cfg, double globalNuggetForWeight = 0.0);

// Recomputes normalized diagonal-precision effectiveWeight in (0, 1] for each
// station using the final fitted global nugget.
void computeEffectiveWeights(StationCalibrationSummary &summary,
                             double fittedNugget);

// Tightens the global nugget MAP prior when per-station heteroscedastic noise
// variances have been empirically learned, avoiding double-counting of
// measurement noise in `nugget + sample.noiseVar`.
LocalKriging::HyperparamPriors tightenNuggetPriorForHeteroscedasticNoise(
    const LocalKriging::HyperparamPriors &basePriors,
    const StationCalibrationSummary &calSummary);
