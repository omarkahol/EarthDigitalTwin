#pragma once

#include "cog_reader.hpp"
#include "elevation.hpp"
#include "kriging.hpp"

#include <array>
#include <atomic>
#include <cstdint>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

struct PrecipL1Sample {
    double rateMmH{0.0};    // NWP/radar hourly precipitation rate (mm/h)
    double pop{0.0};        // Probability of precipitation in [0, 1]
    double weight{0.0};     // Freshness/availability weight in [0, 1]
    int64_t timestampSec{0};
    bool valid{false};
};

// Commercial-safe (CC BY 4.0), zero-key Level-1 precipitation NWP patch cache
// backed by MET Norway Locationforecast 2.0 (/complete: ECMWF HRES globally +
// MEPS in Nordics). Offline-safe: degrades cleanly to valid=false when offline
// or outside the cached viewport patch, and supports synthetic patch injection
// for deterministic offline unit tests.
class MetNoPrecipSource {
  public:
    static constexpr int kPatchDim = 6; // 6x6 = 36 points per regional patch

    explicit MetNoPrecipSource(
        std::string cacheDir = ".cache/baselines/precip_l1",
        std::string userAgent = "earth-weather/1.0 (https://github.com/earth)");

    // Fetches and installs a 6x6 regional patch covering [minLat..maxLat] x
    // [minLon..maxLon] from api.met.no (cached 1h on disk). Thread-safe.
    bool refreshLocalPatchSync(double minLat, double maxLat, double minLon,
                               double maxLon);

    // Clears the installed patch.
    void clearPatch();

    // Injects an in-memory synthetic patch (row-major [hour * ny * nx + y * nx
    // + x], y=0 at minLat .. y=ny-1 at maxLat, x=0 at minLon .. x=nx-1 at
    // maxLon) for offline testing & diagnostics.
    void setSyntheticPatch(double minLat, double maxLat, double minLon,
                           double maxLon, int nx, int ny, int64_t startHourUtc,
                           int numHours, std::vector<float> rateMmH,
                           std::vector<float> pop);

    // Thread-safe bilinear + linear-time sample with exponential staleness
    // decay. Returns valid=false, weight=0.0 if offline, out of bounds, or >12h
    // outside forecast window.
    PrecipL1Sample sample(double latDeg, double lonDeg,
                          int64_t timestampSec) const;

    bool hasValidPatch() const;
    std::string statusSummary() const;

  private:
    struct LocalPatch {
        double minLat{0.0};
        double maxLat{0.0};
        double minLon{0.0};
        double maxLon{0.0};
        int nx{0};
        int ny{0};
        int64_t startHourUtc{0};
        int64_t fetchedAtSec{0};
        int numHours{0};
        // Layout: [hour * ny * nx + iy * nx + ix]
        std::vector<float> rateMmH;
        std::vector<float> pop; // [0, 1]
        bool valid{false};
    };

    std::string cacheDir_;
    std::string userAgent_;
    mutable std::mutex mutex_;
    std::shared_ptr<const LocalPatch> patch_;
    std::string status_{"MET Norway L1 precip: idle"};
};

struct PrecipReconstruction {
    double expectedMmH{0.0};       // Unconditional E[R] = pop * conditionalWetMmH
    double pop{0.0};               // Posterior probability of rain P(R > 0.1 mm/h)
    double conditionalWetMmH{0.0}; // E[R | R > 0.1 mm/h]
    double stdDevMmH{0.0};         // Unconditional std dev (Law of Total Variance)
    double ci95LowMmH{0.0};        // Exact 2.5% hurdle mixture quantile
    double ci95HighMmH{0.0};       // Exact 97.5% hurdle mixture quantile
    double baseRateMmH{0.0};       // Prior conditional wet baseline rate
    double basePop{0.0};           // Prior occurrence probability
    bool valid{false};
};

// CHELSA v2.1 (1 km / 30 arc-sec) monthly 1981-2010 precipitation (`pr`)
// climatology baseline + 10 m DEM orographic upslope/leeward modulation +
// Two-Stage Hurdle Kriging math & variogram priors.
// Thread-safe for concurrent sample*() calls.
class PrecipBaseline {
  public:
    static constexpr double kWetThresholdMmH = 0.1;
    static constexpr double kLogRatioEpsMmH = 0.2;
    static constexpr double kMaxPhysicalRateMmH = 300.0;

    explicit PrecipBaseline(std::string cacheDir = ".cache/baselines/cog");

    // Full 1 km resolution climatological mean hourly precipitation (mm/h)
    // interpolated smoothly by day-of-year (1..366). Falls back to 0.5-deg
    // coarse overview and then to analytic latitude-band climatology.
    double sampleClimatologyMmH(double latDeg, double lonDeg,
                                int dayOfYear) const;
    double sampleClimatologyAtTimestamp(double latDeg, double lonDeg,
                                        int64_t timestampSec) const;

    // Fast 0.5-deg global CHELSA `pr` coarse overview (mm/h).
    double sampleCoarseClimatologyMmH(double latDeg, double lonDeg,
                                      int dayOfYear) const;
    double sampleCoarseClimatologyAtTimestamp(double latDeg, double lonDeg,
                                              int64_t timestampSec) const;

    // Decompose unconditional climatological mean R_clim (mm/h) into:
    //  - climatological wet-hour probability p_clim in [0.02, 0.55]
    //  - conditional wet-hour mean intensity R_wet_clim = R_clim / p_clim (mm/h)
    static double climatologicalPop(double climMmH);
    static double climatologicalWetRateMmH(double climMmH);

    // Analytic latitude-band fallback climatology (mm/h) when offline/nodata.
    static double fallbackClimatologyMmH(double latDeg);

    // Multiplicative orographic upslope enhancement & leeward rain-shadow
    // factor from horizontal wind (u=East, v=North, m/s) and terrain slope
    // (dzDx, dzDy in m/m), optionally modulated by 1km/coarse CHELSA ratio.
    static double orographicFactor(double windUMs, double windVMs, double dzDx,
                                   double dzDy,
                                   double subgridChelsaRatio = 1.0);

    // Computes DEM gradient (dzDx, dzDy) via central differences on
    // ElevationService::sampleDetailed() and evaluates orographicFactor().
    static double orographicFactorFromDem(double latDeg, double lonDeg,
                                          double windUMs, double windVMs,
                                          ElevationService &elevation,
                                          double stepMeters = 500.0,
                                          uint8_t zoom = 11,
                                          double subgridChelsaRatio = 1.0);

    // Log-ratio transform for Stage B conditional wet-station intensity:
    //   y = log((R + eps) / (R_base + eps))
    static double toLogRatio(double rateMmH, double baseRateMmH,
                             double eps = kLogRatioEpsMmH);

    // High-accuracy inverse standard normal CDF (Acklam rational approx).
    static double normalInvCdf(double p);

    // Exact Two-Stage Hurdle reconstruction returning E[R], PoP, conditional
    // wet mean, Law-of-Total-Variance stdDev, and exact asymmetric mixture CI95.
    static PrecipReconstruction reconstructHurdle(
        double occResidualMean, double occResidualStd, double basePop,
        double logRateMean, double logRateStd, double baseRateMmH,
        double eps = kLogRatioEpsMmH);

    // Variogram hyperparameter priors for Stage A (Occurrence Indicator) and
    // Stage B (Conditional Wet Log-Ratio). Placed here to avoid editing
    // include/kriging.hpp during parallel development.
    static LocalKriging::HyperparamPriors forPrecipOccurrence();
    static LocalKriging::HyperparamPriors forPrecipLogRate();

    // CHELSA v2.1 `pr` COG URL for month 1..12.
    static std::string monthUrl(int month1to12);

  private:
    bool ensureMonthOpen(int idx) const;
    bool sampleMonthMmH(int monthIndex0to11, double latDeg, double lonDeg,
                        bool coarseOnly, double &outMmH) const;
    double sampleInternal(double latDeg, double lonDeg, int dayOfYear,
                          bool coarseOnly) const;

    std::string cacheDir_;
    mutable std::array<CogReader, 12> readers_;
    mutable std::array<std::mutex, 12> initMutexes_;
    mutable std::array<std::atomic<int>, 12> initState_; // 0=uninit, 1=ok, -1=fail
};

struct PrecipObservation {
    double latDeg{0.0};
    double lonDeg{0.0};
    double elevationM{0.0};
    double rateMmH{0.0};
    int64_t timestampSec{0};
    std::string stationId;
    double noiseVar{0.15};
    bool isOfficial{true};        // false for CitizenIoT (CWOP/APRS)
    bool isSubHourlyScaled{false}; // true for 10-min * 6 tipping-bucket feeds
    double l1SupportMmH{-1.0};    // < 0 if no L1 NWP/radar sample available
};

struct PrecipQcStats {
    size_t boundsRejected{0};
    size_t stuckWetRejected{0};
    size_t cloggedDryRejected{0};
    size_t wetMadRejected{0};
    size_t huberInflated{0};

    size_t totalRejected() const {
        return boundsRejected + stuckWetRejected + cloggedDryRejected +
               wetMadRejected;
    }
};

// 3-Stage Precipitation-Specific Anti-Outlier QC (in-place):
//  0. Hard physical bounds [0, 300] mm/h + finite check.
//  1. Dry-surrounded stuck wet gauge: rejects R > 2.0 mm/h if >= 4 neighbors
//     within 30 km are all dry (< 0.1 mm/h) and L1 does not support rain
//     (if L1 >= 0.2 mm/h, retains with Huber noise inflation).
//  2. Wet-surrounded clogged dry gauge: rejects R < 0.1 mm/h if >= 4 official
//     neighbors within 25 km all report > 1.0 mm/h with median > 3.0 mm/h.
//  3. Wet-only Spatial MAD in log-ratio space (minScale=0.6, rejectZ=4.0,
//     huberZ=2.8, maxRadiusKm=150) so a dry majority never collapses MAD to 0.
PrecipQcStats filterPrecipOutliers(std::vector<PrecipObservation> &obs,
                                   double baseRateRefMmH = 1.0);

// Two-Stage Hurdle Kriging orchestrator built on two LocalKriging models:
//  - Stage A (occModel_): detrended binary indicator I(R > 0.1) - p_base(x)
//  - Stage B (rateModel_): conditional log-ratio log((R+eps)/(R_base+eps)) on
//    wet stations only (degrades cleanly when wetCount == 0).
class PrecipHurdleKriging {
  public:
    PrecipHurdleKriging() = default;

    void build(const std::vector<PrecipObservation> &rawObs,
               const PrecipBaseline *baseline,
               const MetNoPrecipSource *l1Source = nullptr,
               int64_t refTimestampSec = 0, bool useCoarseL0 = true,
               bool applyQc = true, bool fitLoocv = false,
               double focusLatDeg = 0.0, double focusLonDeg = 0.0);

    PrecipReconstruction query(double latDeg, double lonDeg, double elevM,
                               int64_t timestampSec,
                               const PrecipBaseline *baseline,
                               const MetNoPrecipSource *l1Source = nullptr,
                               double oroFactor = 1.0,
                               bool useCoarseL0 = true,
                               int kNeighbors = 24) const;

    bool isBuilt() const { return built_; }
    size_t totalStations() const { return totalStations_; }
    size_t wetStations() const { return wetStations_; }
    double empiricalOccRho() const { return rhoOcc_; }
    const PrecipQcStats &lastQcStats() const { return qcStats_; }
    const LocalKriging &occurrenceModel() const { return occModel_; }
    const LocalKriging &wetRateModel() const { return rateModel_; }

  private:
    void computePriorAt(double latDeg, double lonDeg, int64_t timestampSec,
                        const PrecipBaseline *baseline,
                        const MetNoPrecipSource *l1Source, double oroFactor,
                        bool useCoarseL0, double &outBasePop,
                        double &outBaseRateMmH) const;

    LocalKriging occModel_;
    LocalKriging rateModel_;
    size_t totalStations_{0};
    size_t wetStations_{0};
    double rhoOcc_{1.0};
    double priorLogRateStd_{0.75};
    PrecipQcStats qcStats_{};
    bool built_{false};
};
