#pragma once

#include "elevation.hpp"
#include "kriging.hpp"
#include "station_provider.hpp"
#include "wind_baseline.hpp"

#include <cstdint>
#include <functional>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <vector>

// 2D horizontal wind vector in meteorological/Cartesian "to" convention:
//   u > 0: blowing toward East  (westerly wind, from 270 deg)
//   v > 0: blowing toward North (southerly wind, from 180 deg)
struct WindVec2 {
    double u{0.0};
    double v{0.0};
    bool valid{false};

    double speed() const;
    WindVec2 normalized() const;
};

// Sub-kilometer 10 m DEM topographic wind modification (Liston & Elder 2006
// MicroMet + Ryan 1977 deflection), using high-pass curvature (< 1 km) so it
// does not double-count 1 km CHELSA / Global Wind Atlas macro exposure.
struct TerrainWindMod {
    double deflectionRad{0.0}; // Added to meteorological "from" azimuth (rad)
    double speedFactor{1.0};   // Multiplicative shelter/speed-up in [0.45, 1.65]
    double slopeRad{0.0};      // Local terrain slope angle (rad)
    double aspectRad{0.0};     // Downslope azimuth CW from North (rad)
    double curvature{0.0};     // Normalized high-pass curvature in [-0.5, 0.5]
};

// Full Hybrid Polar-Vector reconstruction output:
// - Speed comes from log-ratio Kriging (strictly positive, zero shrinkage)
// - Direction comes from unit-vector residual Kriging + L1/DEM baseline
// - Coherence R in [0, 1] quantifies directional agreement and confidence
struct WindVectorReconstruction {
    double u{0.0};            // Eastward component (m/s)
    double v{0.0};            // Northward component (m/s)
    double speedMs{0.0};      // Reconstructed speed mean (m/s)
    double speedStdMs{0.0};   // Reconstructed speed std dev (m/s)
    double speedCi95Low{0.0}; // 95% CI lower bound (m/s)
    double speedCi95High{0.0};// 95% CI upper bound (m/s)
    double dirFromDeg{0.0};   // Meteorological "from" direction in [0, 360)
    double dirStdDeg{0.0};    // Circular angular std dev in [0, 180]
    double coherenceR{0.0};   // Directional coherence R in [0, 1]
    bool valid{false};
};

// Station wind observation for vector detrending / Kriging.
struct WindVectorObs {
    double latDeg{0.0};
    double lonDeg{0.0};
    double elevationM{0.0};
    double speedMs{0.0};
    std::optional<double> dirFromDeg;
    int64_t timestampSec{0};
    std::string stationId;
    QualityTier qualityTier{QualityTier::OfficialNMHS};
    double speedNoiseVar{0.25}; // (m/s)^2
};

// Unit-direction residual sample (du, dv) relative to L1+DEM baseline unit dir.
struct WindDirSample {
    double latDeg{0.0};
    double lonDeg{0.0};
    double elevationM{0.0};
    double du{0.0};
    double dv{0.0};
    double speedMs{0.0};
    double dirFromDeg{0.0};
    int64_t timestampSec{0};
    std::string stationId;
    double noiseVar{0.10};
};

struct WindDirQueryResult {
    double duMean{0.0};
    double duStd{0.0};
    double dvMean{0.0};
    double dvStd{0.0};
    double nearestKm{0.0};
    int stationsUsed{0};
    bool valid{false};
};

// Pluggable L1 synoptic (u10, v10) grid (e.g., NOAA GFS / DWD ICON / ECMWF
// Open Data) with binary disk cache ("WND1") and thread-safe bilinear +
// linear-time sampling. No GRIB2 dependency required.
class L1WindGrid {
  public:
    struct GridData {
        int width{0};
        int height{0};
        double minLat{-90.0};
        double maxLat{90.0};
        double minLon{-180.0};
        double maxLon{180.0};
        bool wrapLon{true};
        int64_t startHourUtc{0};
        int stepSec{3600};
        int numSteps{0};
        // Row-major: [step * height * width + row * width + col],
        // where row 0 = maxLat (+90N), row (height-1) = minLat (-90S).
        std::vector<float> u;
        std::vector<float> v;

        bool isValid() const;
    };

    L1WindGrid() = default;

    bool setGrid(GridData data);
    void clear();
    bool hasGrid() const;

    // Thread-safe bilinear spatial + linear temporal sample (m/s).
    // Returns invalid WindVec2 if no grid is loaded or timestamp is > 6 h
    // outside the grid's time span.
    WindVec2 sample(double latDeg, double lonDeg, int64_t timestampSec) const;

    // Atomic binary cache ("WND1") persistence.
    bool saveBinary(const std::string &path) const;
    bool loadBinary(const std::string &path, int maxAgeSec = 21600);

  private:
    mutable std::mutex mutex_;
    std::shared_ptr<const GridData> grid_;
};

// Shared-Cholesky 2-component Local Kriging for unit-direction residuals
// (du, dv). Factorizes the k x k covariance matrix once and solves both
// components simultaneously (~2x faster than two independent LocalKriging
// instances). Thread-safe for concurrent query() calls after build().
class WindDirectionKriging {
  public:
    WindDirectionKriging() = default;

    void build(const std::vector<WindDirSample> &samples,
               const VariogramParams &params = defaultVariogramParams());

    WindDirQueryResult query(double latDeg, double lonDeg,
                             int kNeighbors = 24) const;

    WindDirQueryResult querySpatioTemporal(double latDeg, double lonDeg,
                                           int64_t targetTimestampSec,
                                           int kNeighbors = 24) const;

    bool isBuilt() const { return built_; }
    size_t sampleCount() const { return samples_.size(); }
    const VariogramParams &variogramParams() const { return params_; }

    static VariogramParams defaultVariogramParams();
    static LocalKriging::HyperparamPriors hyperparamPriors();

  private:
    WindDirQueryResult solveLocal(double latDeg, double lonDeg,
                                  bool useTime, int64_t targetTimestampSec,
                                  int kNeighbors) const;

    std::vector<WindDirSample> samples_;
    std::vector<glm::dvec3> unitPoints_;
    SphereKDTree kdTree_;
    VariogramParams params_{defaultVariogramParams()};
    bool built_{false};
};

// Vector Wind Baseline & Hybrid Polar-Vector fusion engine:
// - Convention conversion (meteorological "from" <-> Cartesian (u, v) "to")
// - Calm / 0 deg / VRB guard and speed-aware directional noise variance
// - L1 synoptic wind grid / custom callback + geostrophic/Ekman fallback
// - 10 m DEM MicroMet / Ryan (1977) topographic deflection & high-pass shelter
// - Hybrid Polar-Vector reconstruction with directional coherence R in [0, 1]
// - Equirectangular RG32F (u, v) field builder for WindParticleSystem
class WindVectorBaseline {
  public:
    using L1WindCallback =
        std::function<WindVec2(double latDeg, double lonDeg, int64_t tsSec)>;
    using ElevSampler = std::function<double(double latDeg, double lonDeg)>;
    using MslpSamplerHpa =
        std::function<double(double latDeg, double lonDeg, int64_t tsSec)>;

    // Calm threshold (m/s): below this speed, wind direction is unreliable
    // and excluded from direction Kriging (still included in speed Kriging).
    static constexpr double kCalmSpeedMs = 0.5;
    // WMO/METAR/CWOP often encode calm as dir == 0 deg with near-zero speed.
    static constexpr double kZeroDirCalmGuardMs = 0.8;

    WindVectorBaseline() = default;

    // Attach an L1 synoptic wind grid (e.g. GFS / ICON / ECMWF Open Data).
    void setL1Grid(std::shared_ptr<const L1WindGrid> grid);
    // Attach a custom L1 synoptic wind callback (takes precedence if set).
    void setL1Callback(L1WindCallback cb);
    // Attach an MSLP sampler (hPa) for automatic geostrophic + Ekman fallback.
    void setMslpFallback(MslpSamplerHpa mslpHpaFn, bool isLandDefault = true);

    // Samples L1 synoptic (u, v) in m/s: custom callback -> L1WindGrid ->
    // geostrophic/Ekman fallback from MSLP -> invalid WindVec2.
    WindVec2 sampleL1BaselineUV(double latDeg, double lonDeg,
                                int64_t timestampSec) const;

    // Modulates 1 km CHELSA/GWA speed baseline by synoptic L1 speed anomaly
    // ratio clamp(V_l1 / V_chelsa_coarse, 0.35, 3.0) when L1 is valid.
    static double modulateSpeedBaseline(double chelsa10m,
                                        double chelsa10mCoarse,
                                        const WindVec2 &l1UV);

    // Convention conversions:
    //   dirFromDeg: meteorological "from" azimuth CW from North [0, 360]
    //   (u, v):     vector "to" (u = East, v = North) in m/s
    static WindVec2 metDirSpeedToUV(double dirFromDeg, double speedMs);
    static double uvToMetDirDeg(double u, double v);
    static double wrapDeg360(double deg);
    static double angularDiffDeg(double aDeg, double bDeg);

    // Calm & sentinel validation: rejects non-finite, speed < 0.5 m/s,
    // out-of-range angles, and WMO/METAR calm sentinel (dir == 0 && speed < 0.8).
    static bool isValidDirectionObs(double speedMs, double dirFromDeg);

    // Speed-aware directional unit-vector noise variance:
    //   sigma_dir^2 = sigma_tier^2 + c0^2 / (V^2 + V0^2)
    static double directionNoiseVar(double speedMs, QualityTier tier);

    // Delta-method mapping of speed noise variance (m/s)^2 into log-ratio space.
    static double speedLogRatioNoiseVar(double speedMs, double speedNoiseVar);

    // Geostrophic + Ekman surface-friction wind from horizontal MSLP gradients
    // (dP/dx eastward, dP/dy northward, in Pa/m). Smoothly damped across the
    // equatorial band |lat| < 10 deg; flips Coriolis & inflow sign in SH.
    static WindVec2 geostrophicFallbackUV(double latDeg, double dPdxPaPerM,
                                          double dPdyPaPerM,
                                          double airDensityKgM3 = 1.225,
                                          bool isLand = true);

    // Finite-difference geostrophic + Ekman fallback from an MSLP(lat, lon)
    // field in hPa (default half-step = 50 km).
    static WindVec2 geostrophicFromMslp(double latDeg, double lonDeg,
                                        int64_t timestampSec,
                                        const MslpSamplerHpa &mslpHpaFn,
                                        bool isLand = true,
                                        double stepKm = 50.0);

    // Liston & Elder (2006) MicroMet + Ryan (1977) topographic deflection and
    // high-pass (< 1 km) shelter/speed-up using a generic elevation sampler.
    static TerrainWindMod evaluateTerrainModFromDem(
        double latDeg, double lonDeg, double refDirFromRad,
        const ElevSampler &sampleElevM, double fineStepM = 100.0,
        double macroStepM = 500.0);

    // Convenience overload backed by ElevationService (z=13 fine, z=11 macro).
    static TerrainWindMod evaluateTerrainMod(double latDeg, double lonDeg,
                                             double refDirFromRad,
                                             ElevationService &elev);

    // Apply TerrainWindMod to a baseline (u, v) vector.
    static WindVec2 applyTerrainMod(const WindVec2 &baseUV,
                                    const TerrainWindMod &mod);

    // Hybrid Polar-Vector reconstruction combining log-ratio speed posterior
    // with unit-vector direction residual posterior and baseline unit dir.
    static WindVectorReconstruction reconstruct(
        double rSpeedMean, double rSpeedStd, double base10m, double base100m,
        bool extrapolate100m, const WindVec2 &baseUnitDir, double duMean,
        double duStd, double dvMean, double dvStd);

    // Builds an equirectangular RG32F interleaved (u, v) buffer matching
    // WindParticleSystem::uploadWindField() layout (row 0 = +90N, col 0 = -180W).
    static void buildParticleFieldRG32F(
        int width, int height,
        const std::function<WindVec2(double latDeg, double lonDeg)> &evalFn,
        std::vector<float> &outInterleavedUV);

  private:
    mutable std::mutex mutex_;
    std::shared_ptr<const L1WindGrid> l1Grid_;
    L1WindCallback l1Callback_;
    MslpSamplerHpa mslpFallback_;
    bool mslpIsLandDefault_{true};
};

// Circular Spatial MAD + Huber QC filter for wind direction residuals.
// Evaluates each station against up to 12 nearest neighbors within maxRadiusKm
// (skipping isolated stations with < 3 neighbors):
// - Hard-rejects when neighbor coherence R_nbr > 0.7, speed > 3 m/s, and
//   |delta_theta| > max(75 deg, rejectZ * max(10 deg, 1.4826 * MAD_theta)).
// - Softly inflates noiseVar via Huber weighting for moderate deviations.
// Returns the number of hard-rejected direction samples removed.
size_t filterDirectionOutliersCircularMAD(std::vector<WindDirSample> &samples,
                                          double rejectZ = 4.0,
                                          double huberZ = 2.8,
                                          double maxRadiusKm = 250.0);
