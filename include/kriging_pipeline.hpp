#pragma once

#include "chelsa_baseline.hpp"
#include "cloud_baseline.hpp"
#include "dataset.hpp"
#include "elevation.hpp"
#include "humidity_baseline.hpp"
#include "kriging.hpp"
#include "precip_baseline.hpp"
#include "pressure_baseline.hpp"
#include "solar_baseline.hpp"
#include "station_provider.hpp"
#include "wind_baseline.hpp"

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <memory>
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
};

const char *kernelName(KernelType k);

ElevationPrior elevationPriorForMode(BaselineMode mode,
                                     const DatasetDisplayConfig &cfg,
                                     bool useCoarseGlobal = false);

LocalKriging::HyperparamPriors hyperparamPriorsForMode(BaselineMode mode);

size_t applySpatialMadQc(std::vector<KrigingSample> &samples,
                         BaselineMode mode);

std::vector<KrigingSample> buildDetrendedSamples(
    const std::vector<DataPoint> &pts, BaselineMode mode,
    const BaselineRefs &refs, int64_t fallbackTimestamp,
    bool useCoarseGlobal = true, const GeoBounds *fineBounds = nullptr,
    double *outCloudRho = nullptr);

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

    bool hasSensors() const {
        if (mode == BaselineMode::Precipitation) {
            return !precipOccSamples.empty() && precipOccModel.isBuilt();
        }
        return !samples.empty() && model.isBuilt();
    }

    KrigingResult queryAt(double latDeg, double lonDeg, double elevM,
                          int64_t tSec, int64_t minWinSec,
                          std::vector<KrigingSample> &winBuf,
                          double defaultMean = 0.0) const;

    PrecipReconstruction queryPrecipAt(
        double latDeg, double lonDeg, double elevM, int64_t tSec,
        const PrecipBaseline *precipBaseline,
        std::vector<KrigingSample> &winBuf,
        int *outStationsUsed = nullptr,
        double *outNearestKm = nullptr) const;
};

// Unified detrending, Spatial-MAD QC, seeding, and 4D spatio-temporal LOOCV
// fitting for any weather variable. For BaselineMode::Precipitation, builds
// and fits both Stage A (binary occurrence) and Stage B (wet-only log-ratio).
SpatioTemporalModel fitSpatioTemporalVar(
    const std::vector<DataPoint> &histPts, WeatherVar var, BaselineMode mode,
    const BaselineRefs &refs, int64_t fallbackTimestamp,
    const GeoBounds *fineBounds = nullptr,
    const std::atomic<bool> *cancelFlag = nullptr);
