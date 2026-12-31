#pragma once

#include "advection_geostrophic.hpp"
#include "chelsa_baseline.hpp"
#include "cloud_baseline.hpp"
#include "dataset.hpp"
#include "dynamical_baseline.hpp"
#include "elevation.hpp"
#include "humidity_baseline.hpp"
#include "kriging.hpp"
#include "precip_baseline.hpp"
#include "pressure_baseline.hpp"
#include "solar_baseline.hpp"
#include "station_calibration.hpp"
#include "station_provider.hpp"
#include "wind_baseline.hpp"

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <string>
#include <vector>

enum class BaselineMode {
    None,
    ChelsaTemp,
    SolarClearSky,
    WindLogRatio,
    CloudCover,
    PressureMslp,
    HumidityRh,
    Precipitation,
};

struct BaselineRefs {
    std::shared_ptr<const ChelsaBaseline> chelsa;
    std::shared_ptr<const WindBaseline> wind;
    std::shared_ptr<const CloudBaseline> cloud;
    std::shared_ptr<const PressureBaseline> pressure;
    std::shared_ptr<const HumidityBaseline> humidity;
    std::shared_ptr<const PrecipBaseline> precip;
    std::shared_ptr<ElevationService> elevation;
    bool solarUseCloud{false};
    double windFromDeg{std::numeric_limits<double>::quiet_NaN()};
};

const char *kernelName(KernelType k);

ElevationPrior elevationPriorForMode(BaselineMode mode,
                                     const DatasetDisplayConfig &cfg,
                                     bool useCoarseGlobal = false);

LocalKriging::HyperparamPriors hyperparamPriorsForMode(BaselineMode mode);

struct StationProvenanceRecord {
    std::string variable;
    std::string stationId;
    double latDeg{0.0};
    double lonDeg{0.0};
    double elevationM{0.0};
    double distanceKm{-1.0};
    int qualityTier{2};
    int rawCount{0};
    int keptCount{0};
    int qcRejectedCount{0};
    double learnedBias{0.0};
    double empiricalNoiseStd{0.0};
    double effectiveWeight{1.0};
    int biasSampleCount{0};
};

struct QcRejectionRecord {
    std::string variable;
    std::string stationId;
    int64_t timestampSec{0};
    double latDeg{0.0};
    double lonDeg{0.0};
    double elevationM{0.0};
    double residualValue{0.0};
    std::string reason;
};

size_t applySpatialMadQc(
    std::vector<KrigingSample> &samples, BaselineMode mode,
    std::vector<QcRejectionRecord> *outRejections = nullptr,
    const std::string &varLabel = "");

using L1OffsetCallback =
    std::function<bool(double lat, double lon, int64_t ts, double &outL1)>;

// Builds a zero-mean synoptic anomaly L1OffsetCallback from a DynamicalSample
// series using DynamicalBaseline::computeSeriesMeans + extractSynopticAnomaly,
// avoiding static coarse-grid elevation/microclimate bias injection.
L1OffsetCallback makeDynamicalL1Callback(
    const std::vector<DynamicalSample> &series, BaselineMode mode);

std::vector<KrigingSample> buildDetrendedSamples(
    const std::vector<DataPoint> &pts, BaselineMode mode,
    const BaselineRefs &refs, int64_t fallbackTimestamp,
    bool useCoarseGlobal = true, const GeoBounds *fineBounds = nullptr,
    double *outCloudRho = nullptr, const L1OffsetCallback &l1Offset = {},
    double *outL1Rho = nullptr);

std::shared_ptr<PrecipHurdleKriging> buildPrecipHurdleModel(
    const std::vector<DataPoint> &pts,
    const std::shared_ptr<const PrecipBaseline> &precip, int64_t tsSec,
    bool useCoarseL0, bool fitLoocv, double focusLatDeg, double focusLonDeg);

struct SpatioTemporalModel {
    BaselineMode mode{BaselineMode::None};
    LocalKriging model;
    VariogramParams vp{};
    std::vector<KrigingSample> samples;

    // Stage A (Occurrence) for BaselineMode::Precipitation; Stage B (wet-only
    // intensity) uses `model`, `vp`, `samples`.
    LocalKriging precipOccModel;
    VariogramParams precipOccVp{};
    std::vector<KrigingSample> precipOccSamples;

    double cloudRho{1.0};
    double l1Rho{0.0};

    LoocvMetrics loocv{};
    LoocvMetrics precipOccLoocv{};
    std::vector<StationProvenanceRecord> stationAudit;
    std::vector<QcRejectionRecord> qcRejections;

    bool hasSensors() const {
        if (mode == BaselineMode::Precipitation) {
            return !precipOccSamples.empty() && precipOccModel.isBuilt();
        }
        return !samples.empty() && model.isBuilt();
    }

    KrigingResult queryAt(double latDeg, double lonDeg, double elevM,
                          int64_t tSec, int64_t minWinSec,
                          std::vector<KrigingSample> &winBuf,
                          double defaultMean = 0.0,
                          const double *queryCovariates = nullptr,
                          uint8_t numQueryCovariates = 0) const;

    PrecipReconstruction queryPrecipAt(
        double latDeg, double lonDeg, double elevM, int64_t tSec,
        const PrecipBaseline *precipBaseline,
        std::vector<KrigingSample> &winBuf,
        int *outStationsUsed = nullptr,
        double *outNearestKm = nullptr) const;
};

// Unified detrending, Spatial-MAD QC, per-station bias/reliability calibration,
// seeding, and 4D spatio-temporal LOOCV fitting for any weather variable.
// For BaselineMode::Precipitation, builds and fits both Stage A (binary
// occurrence) and Stage B (wet-only log-ratio).
SpatioTemporalModel fitSpatioTemporalVar(
    const std::vector<DataPoint> &histPts, WeatherVar var, BaselineMode mode,
    const BaselineRefs &refs, int64_t fallbackTimestamp,
    const GeoBounds *fineBounds = nullptr,
    const std::atomic<bool> *cancelFlag = nullptr,
    double queryLatDeg = std::numeric_limits<double>::quiet_NaN(),
    double queryLonDeg = std::numeric_limits<double>::quiet_NaN(),
    const L1OffsetCallback &l1Offset = {},
    const AdvectionVelocity &advection = {});
