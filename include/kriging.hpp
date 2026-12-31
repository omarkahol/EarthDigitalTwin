#pragma once

#include "advection_geostrophic.hpp"

#include <glm/vec3.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

inline constexpr size_t kMaxExtraCovariates = 3;

struct KrigingSample {
    double latDeg{0.0};
    double lonDeg{0.0};
    double elevationM{0.0};
    double value{0.0};
    int64_t timestampSec{0};
    std::string stationId;
    double noiseVar{0.0};
    std::array<double, kMaxExtraCovariates> covariates{};
    uint8_t numCovariates{0};
};

enum class KernelType { Matern32, Exponential, Spherical };

struct VariogramParams {
    KernelType kernel{KernelType::Matern32};
    double nugget{0.25};
    double sill{4.0};
    double rangeKm{350.0};
    double timeRangeHours{4.0};
};

struct ElevationPrior {
    bool enabled{true};
    double priorSlopePerKm{-6.5};
    double priorStdPerKm{4.0};
    bool useLatitudeBaseline{true};
    std::array<double, kMaxExtraCovariates> covariatePriorStd{};
    uint8_t numCovariates{0};
};

struct KrigingResult {
    double mean{0.0};
    double stdDev{0.0};
    double ci95Low{0.0};
    double ci95High{0.0};
    double localLapsePerKm{0.0};
    double nearestKm{0.0};
    int stationsUsed{0};
    bool valid{false};
};

struct LoocvMetrics {
    int nEval{0};
    double rmse{0.0};
    double mae{0.0};
    double bias{0.0};
    double ci95Coverage{0.0};
    double meanZ2{0.0};
    bool valid{false};
};

namespace kriging_math {

inline constexpr double kEarthRadiusKm = 6371.0;

// Convert (latDeg, lonDeg) to unit vector on S^2 matching Earth globe axes:
// +Y = North Pole, +X = 0N 0E, -Z = 0N 90E.
glm::dvec3 latLonToUnitSphere(double latDeg, double lonDeg);

// 3D Euclidean chordal distance ||a - b||_2 in unit-sphere coordinates [0, 2].
double chordalDistance(const glm::dvec3 &a, const glm::dvec3 &b);

// Chordal distance scaled by Earth radius (km).
double chordalDistanceKm(const glm::dvec3 &a, const glm::dvec3 &b);

// Exact great-circle arc distance (km) derived from chordal distance.
double greatCircleDistanceKm(const glm::dvec3 &a, const glm::dvec3 &b);

// Positive-definite correlation kernel k(u) for normalized distance u >= 0.
double evaluateKernel(KernelType kernel, double u);

} // namespace kriging_math

// Fast 3D KD-tree over unit-sphere coordinates (x, y, z) on S^2 using chordal
// distance r = ||p - q||_2 = 2 * sin(psi / 2). Thread-safe for concurrent
// knnQuery() calls after build().
class SphereKDTree {
  public:
    struct Neighbor {
        size_t index{0};
        double chordalDist{0.0};
        double distanceKm{0.0};
    };

    SphereKDTree() = default;

    void build(const std::vector<glm::dvec3> &points);
    void clear();

    bool empty() const { return items_.empty(); }
    size_t size() const { return items_.size(); }

    // Exact k-nearest neighbors sorted by ascending chordal distance.
    std::vector<Neighbor> knnQuery(const glm::dvec3 &queryPoint, int k) const;
    std::vector<Neighbor> knnQueryLatLon(double latDeg, double lonDeg,
                                         int k) const;

    // Zero-allocation radius-bounded k-NN query (up to 32 neighbors) writing
    // original indices within chordal distance^2 <= maxChordSq into outIndices
    // (unsorted). Returns the number of neighbors written.
    size_t knnQueryIndicesRadius(const glm::dvec3 &queryPoint, int k,
                                 double maxChordSq,
                                 size_t *outIndices) const;

  private:
    struct Item {
        glm::dvec3 pos;
        size_t originalIndex{0};
    };

    struct Node {
        int splitAxis{-1}; // -1 for leaf
        double splitVal{0.0};
        int left{-1};
        int right{-1};
        size_t begin{0};
        size_t end{0};
    };

    int buildRecursive(size_t begin, size_t end);

    std::vector<Item> items_;
    std::vector<Node> nodes_;
    int root_{-1};
};

// Local Bayesian Universal Kriging on S^2 with:
// - 3D KD-tree k-NN lookup on unit-sphere chordal distance
// - Global latitude baseline a + b * cos(lat) (optional)
// - Regularized local elevation lapse-rate deviation delta_beta ~ N(0, priorStd^2)
// - Empirical variogram fitting on residuals
// - Separable spatio-temporal kriging for unsynced station timestamps
// Thread-safe for concurrent query() / querySpatioTemporal() calls after build().
class LocalKriging {
  public:
    LocalKriging() = default;

    void build(const std::vector<KrigingSample> &samples,
               const VariogramParams &params = {},
               const ElevationPrior &elevPrior = {});

    void setVariogramParams(const VariogramParams &params);
    void setElevationPrior(const ElevationPrior &elevPrior);
    void setAdvectionVelocity(const AdvectionVelocity &adv);
    const AdvectionVelocity &advectionVelocity() const { return advection_; }

    // Estimate nugget, sill, and rangeKm from binned empirical variogram on
struct HyperparamPriors {
    double rangeMeanKm{120.0};
    double rangeLogStd{1.0};
    double minRangeKm{15.0};
    double maxRangeKm{1500.0};

    double nuggetMean{0.5};
    double nuggetLogStd{1.0};
    double minNugget{0.04};
    double maxNugget{4.0};

    double sillLogStd{1.2};
    double maxSill{0.0}; // 0 = derive from sample variance only

    double timeRangeMeanHours{6.0};
    double timeRangeLogStd{1.0};
    double minTimeRangeHours{0.5};
    double maxTimeRangeHours{48.0};

    static HyperparamPriors forTemperature() {
        HyperparamPriors p;
        p.rangeMeanKm = 120.0;
        p.nuggetMean = 0.5;
        p.minNugget = 0.04;
        p.maxNugget = 3.0;
        p.sillLogStd = 0.8;
        p.maxSill = 25.0;
        p.timeRangeMeanHours = 8.0;
        p.minTimeRangeHours = 1.0;
        p.maxTimeRangeHours = 48.0;
        return p;
    }

    static HyperparamPriors forSolarKt() {
        HyperparamPriors p;
        p.rangeMeanKm = 100.0;
        p.nuggetMean = 0.008;
        p.minNugget = 0.001;
        p.maxNugget = 0.05;
        p.sillLogStd = 0.7;
        p.maxSill = 0.25;
        p.timeRangeMeanHours = 2.0;
        p.minTimeRangeHours = 0.5;
        p.maxTimeRangeHours = 12.0;
        return p;
    }

    static HyperparamPriors forWind() {
        HyperparamPriors p;
        p.rangeMeanKm = 100.0;
        p.minRangeKm = 30.0;
        p.nuggetMean = 0.08;
        p.minNugget = 0.005;
        p.maxNugget = 0.25;
        p.sillLogStd = 0.7;
        p.maxSill = 0.40;
        p.timeRangeMeanHours = 4.0;
        p.minTimeRangeHours = 0.5;
        p.maxTimeRangeHours = 24.0;
        return p;
    }
};

    // residuals. Updates internal VariogramParams and returns the result.
    VariogramParams fitVariogram();

    // Rasmussen & Williams (2006) §5.4.2 Analytical LOOCV hyperparameter
    // optimization with log-normal MAP priors on a local subset around
    // (focusLatDeg, focusLonDeg).
    VariogramParams fitVariogramLOOCV(double focusLatDeg, double focusLonDeg,
                                      const HyperparamPriors &priors,
                                      size_t maxSubset = 140);

    // 4-parameter spatio-temporal LOOCV (rangeKm, timeRangeHours, sill, nugget)
    // for separable kernel C(dx, dt) = sill * k_s(dx / rangeKm) * k_t(|dt| / timeRangeHours).
    VariogramParams fitSpatioTemporalLOOCV(
        const std::vector<KrigingSample> &spaceTimeSamples,
        const HyperparamPriors &priors,
        size_t maxSubset = 140);

    // Exact Rasmussen & Williams (2006) §5.4.2 analytical LOOCV on the
    // stratified spatio-temporal subsample at the current VariogramParams
    // and ElevationPrior.
    LoocvMetrics evaluateSpatioTemporalLOOCV(
        const std::vector<KrigingSample> &allSamples) const;

    // Spatial Local Bayesian Universal Kriging query.
    KrigingResult query(double latDeg, double lonDeg, double elevationM,
                        int kNeighbors = 24,
                        const double *queryCovariates = nullptr,
                        uint8_t numQueryCovariates = 0) const;

    // KD-tree-backed spatio-temporal query on the built sample set.
    KrigingResult querySpatioTemporalAt(
        double latDeg, double lonDeg, double elevationM,
        int64_t targetTimestampSec, int kNeighbors = 24,
        const double *queryCovariates = nullptr,
        uint8_t numQueryCovariates = 0) const;

    // Spatio-temporal kriging with separable kernel:
    //   C(dx, dt) = sill * k_s(r_s / rangeKm) * k_t(|dt| / timeRangeHours)
    //               + nugget * delta_ij
    // Handles unsynced station timestamps without pre-interpolation.
    KrigingResult querySpatioTemporal(
        double latDeg, double lonDeg, double elevationM,
        int64_t targetTimestampSec,
        const std::vector<KrigingSample> &localSpaceTimeSamples,
        int maxSamples = 48, const double *queryCovariates = nullptr,
        uint8_t numQueryCovariates = 0) const;

    // Return indices into samples() of the k nearest stations on S^2.
    std::vector<size_t> nearestIndices(double latDeg, double lonDeg,
                                       int k) const;

    bool isBuilt() const { return built_; }
    size_t sampleCount() const { return samples_.size(); }
    const std::vector<KrigingSample> &samples() const { return samples_; }
    const VariogramParams &variogramParams() const { return params_; }
    const ElevationPrior &elevationPrior() const { return elevPrior_; }
    double baselineIntercept() const { return baseA_; }
    double baselineCosLatSlope() const { return baseB_; }

    void setConformalScale(double scale);
    double conformalScale() const { return conformalScale_; }

  private:
    void fitBaseline();
    double evaluateBaseline(double latDeg, double elevationM, double a,
                            double b) const;
    KrigingResult solveLocalSystem(
        const std::vector<glm::dvec3> &pts, const std::vector<double> &elevKm,
        const std::vector<double> &residuals,
        const std::vector<double> &sampleNoiseVar,
        const std::vector<int64_t> *timestamps,
        const std::vector<std::array<double, kMaxExtraCovariates>> *sampleCovs,
        uint8_t activeExtraCovCount, const glm::dvec3 &queryPt,
        double queryLatDeg, double queryElevKm, int64_t targetTimestampSec,
        const double *queryCovs, uint8_t queryCovCount, double baseA,
        double baseB, double nearestKm) const;

    std::vector<KrigingSample> samples_;
    std::vector<glm::dvec3> unitPoints_;
    std::vector<double> residuals_;
    SphereKDTree kdTree_;
    VariogramParams params_;
    ElevationPrior elevPrior_;
    AdvectionVelocity advection_{};
    glm::dvec3 advectionV3DKmH_{0.0};
    double baseA_{0.0};
    double baseB_{0.0};
    mutable double conformalScale_{1.0};
    bool built_{false};
};

struct SpatialMadRejection {
    KrigingSample sample;
    double zScore{0.0};
    std::string reason;
};

// Universal Spatial MAD + Huber Anti-Outlier QC filter.
// Builds a SphereKDTree over `samples`, evaluates each station against up to
// 12 nearest neighbors within `maxRadiusKm` (skipping stations with < 3
// neighbors so isolated ocean/polar stations are never dropped):
//   - Hard-rejects stations with robust Z-score > `rejectZ` (or non-finite
//     values) by compacting `samples` in-place.
//   - Softly inflates `noiseVar` via Huber-style down-weighting for stations
//     with `huberZ < z <= rejectZ`.
// Recommended `minScale`: 1.2 (°C) for Temperature, 0.15 (k_t) for Solar.
// Returns the number of hard-rejected outlier stations removed.
size_t filterOutliersSpatialMAD(
    std::vector<KrigingSample> &samples, double minScale,
    double rejectZ = 4.0, double huberZ = 2.8, double maxRadiusKm = 250.0,
    std::vector<SpatialMadRejection> *outRejected = nullptr);
