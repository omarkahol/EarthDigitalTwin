#pragma once

#include "kriging.hpp"
#include "station_provider.hpp"

#include <cstdint>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

struct MidFidelitySample {
    double value{0.0};   // Raw physical value (Temp C, Solar W/m2, Wind m/s)
    double stdDev{0.0};  // Base uncertainty in physical units
    double weight{0.0};  // Freshness/availability weight in [0, 1]
    int64_t timestampSec{0};
    bool valid{false};
};

class IMidFidelitySource {
  public:
    virtual ~IMidFidelitySource() = default;
    virtual std::string name() const = 0;
    virtual bool refreshGlobalCoarse(const std::string &cacheDir) = 0;
    virtual bool refreshViewportTile(double latDeg, double lonDeg,
                                     const std::string &cacheDir) = 0;
    virtual MidFidelitySample sample(WeatherVar var, double latDeg,
                                     double lonDeg,
                                     int64_t targetTimestampSec) const = 0;
    virtual std::string statusSummary() const = 0;
};

// Purely in-memory Level-1 coarse grid source (zero network calls).
class GridMidFidelitySource final : public IMidFidelitySource {
  public:
    static constexpr int kCoarseLon = 18;
    static constexpr int kCoarseLat = 9;

    GridMidFidelitySource() = default;

    std::string name() const override { return "Grid"; }
    bool refreshGlobalCoarse(const std::string &cacheDir) override;
    bool refreshViewportTile(double latDeg, double lonDeg,
                             const std::string &cacheDir) override;
    MidFidelitySample sample(WeatherVar var, double latDeg, double lonDeg,
                             int64_t targetTimestampSec) const override;
    std::string statusSummary() const override;

    // For testing & diagnostics: inject a synthetic coarse grid directly.
    void setSyntheticCoarseGrid(const std::vector<double> &tempC,
                                const std::vector<double> &solarWm2,
                                const std::vector<double> &windMs,
                                int64_t timestampSec);

    bool getCoarseData(std::vector<double> &outTempC,
                       std::vector<double> &outSolarWm2,
                       std::vector<double> &outWindMs,
                       int64_t &outTimestampSec) const;

  private:
    struct CoarseGrid {
        std::vector<double> tempC;
        std::vector<double> solarWm2;
        std::vector<double> windMs;
        int64_t timestampSec{0};
        bool valid{false};
    };

    mutable std::mutex mutex_;
    CoarseGrid coarse_;
};

// Immutable, lock-free, zero-allocation snapshot for per-pixel evaluation.
struct MidFidelitySnapshot {
    int width{18};
    int height{9};
    std::vector<double> tempC;
    std::vector<double> solarWm2;
    std::vector<double> windMs;
    int64_t timestampSec{0};
    bool valid{false};

    MidFidelitySample sampleFast(WeatherVar var, double latDeg, double lonDeg,
                                 int64_t targetTimestampSec) const;
};

// Fail-safe Level-1 stack chaining ordered IMidFidelitySource providers with
// smooth exponential staleness decay w1(dt) = exp(-dt / tau) and inflated sigma.
class FailSafeMidFidelityStack {
  public:
    void addSource(std::shared_ptr<IMidFidelitySource> source);

    bool refreshGlobalCoarse(const std::string &cacheDir);
    bool refreshViewportTileIfSparse(double latDeg, double lonDeg,
                                     double nearestSensorKm,
                                     int sensorsInViewport,
                                     const std::string &cacheDir);

    // Samples best available source and applies exponential staleness decay.
    // Returns valid=false, weight=0.0 when all sources are offline/expired.
    MidFidelitySample sample(WeatherVar var, double latDeg, double lonDeg,
                             int64_t targetTimestampSec) const;

    // Captures an immutable lock-free snapshot for fast per-pixel evaluation.
    std::shared_ptr<const MidFidelitySnapshot> snapshot() const;

    std::string statusSummary() const;

  private:
    mutable std::mutex mutex_;
    std::vector<std::shared_ptr<IMidFidelitySource>> sources_;
};

// Recursive 3-level Multi-Fidelity Co-Kriging estimator (L0 -> L1 -> L2):
//   m1(x) = f0(x) + rho * w1(x) * (mu1(x) - f0(x))
//   mu2(x) = m1(x) + delta2(x)
//   sigma2(x) = sqrt((rho * w1(x) * sigma1(x))^2 + sigma_delta2(x)^2)
class MultiFidelityEstimator {
  public:
    // Fits regularized empirical cross-fidelity correlation rho in [0.0, 1.1]
    // from co-located L2 vs L1 anomalies over L0. Shrinks toward 0 if N < 8.
    static double fitEmpiricalRho(const std::vector<double> &l2Anomalies,
                                  const std::vector<double> &l1Anomalies,
                                  const std::vector<double> &l1Weights);

    // Fits regularized synoptic anomaly coupling rho in [0.0, 1.0] after
    // centering both L2 residuals and L1 anomalies around their weighted means,
    // preventing static coarse-grid elevation/microclimate offsets from biasing
    // rho or corrupting 1 km L0 climatologies. Shrinks toward 0 when N < 8 or
    // uncorrelated.
    static double fitSynopticAnomalyRho(const std::vector<double> &l2Residuals,
                                        const std::vector<double> &l1Anomalies,
                                        const std::vector<double> &l1Weights);

    // Combines L0 baseline, L1 sample, and L2 Kriging residual posterior.
    static KrigingResult combine(double baseL0,
                                 const MidFidelitySample &l1Transformed,
                                 double rho, const KrigingResult &l2Residual);
};
