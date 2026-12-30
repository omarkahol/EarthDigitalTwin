#pragma once

#include "cog_reader.hpp"

#include <array>
#include <atomic>
#include <cstdint>
#include <mutex>
#include <string>

struct WindReconstruction {
    double mean{0.0};
    double stdDev{0.0};
    double ci95Low{0.0};
    double ci95High{0.0};
};

// Global 1 km mean wind speed baseline + Multiplicative Log-Ratio transform.
// Streams & caches CHELSA v2.1 monthly 10m surface wind speed (sfcWind) via
// CogReader by default (and supports optional local/remote Global Wind Atlas
// U_10m / U_100m GeoTIFFs when provided), with neutral-stability power-law
// vertical shear to 100m hub height and graceful analytic fallback if offline.
class WindBaseline {
  public:
    explicit WindBaseline(std::string cacheDir = ".cache/baselines/cog");

    // Optionally attach local or remote Global Wind Atlas GeoTIFFs for U_10m
    // and/or U_100m (takes priority over CHELSA sfcWind when open & valid).
    void setCustomGeoTiffs(const std::string &u10mUrlOrPath,
                           const std::string &u100mUrlOrPath = "");

    // Full 1 km climatological 10m / 100m mean wind speed (m/s).
    double sample10m(double latDeg, double lonDeg, int dayOfYear = 182,
                     double elevM = 0.0) const;
    double sample100m(double latDeg, double lonDeg, int dayOfYear = 182,
                      double elevM = 0.0) const;

    // Fast 0.5-deg global overview 10m / 100m wind speed (~1s cold once, 1ms warm)
    // ideal for 6,000-station detrending and 512x256 global grids.
    double sample10mCoarse(double latDeg, double lonDeg, int dayOfYear = 182,
                           double elevM = 0.0) const;
    double sample100mCoarse(double latDeg, double lonDeg, int dayOfYear = 182,
                            double elevM = 0.0) const;

    // Convenience timestamp overloads.
    double sample10mAtTimestamp(double latDeg, double lonDeg,
                                int64_t timestampSec,
                                double elevM = 0.0) const;
    double sample100mAtTimestamp(double latDeg, double lonDeg,
                                 int64_t timestampSec,
                                 double elevM = 0.0) const;
    double sample10mCoarseAtTimestamp(double latDeg, double lonDeg,
                                      int64_t timestampSec,
                                      double elevM = 0.0) const;
    double sample100mCoarseAtTimestamp(double latDeg, double lonDeg,
                                       int64_t timestampSec,
                                       double elevM = 0.0) const;

    static constexpr double kLogRatioEpsMs = 0.5;

    // Multiplicative Log-Ratio forward transform:
    //   r = log((max(obsMs, 0.0) + 0.5) / max(base10m, 0.5))
    static double toLogRatio(double obsMs, double base10m);

    // Exact log-normal reconstruction U_target * exp(r) (strictly positive).
    static WindReconstruction fromLogRatio(double rMean, double rStd,
                                           double base10m, double base100m,
                                           bool extrapolate100m);

    static double fallbackWind10m(double elevM);
    static double shear10mTo100m(double u10m, double elevM);
    static std::string chelsaWindMonthUrl(int month1to12);

  private:
    bool ensureMonthOpen(int idx) const;
    bool sampleChelsaMonthMs(int monthIndex0to11, double latDeg, double lonDeg,
                             bool coarseOnly, double &outMs) const;
    double sample10mInternal(double latDeg, double lonDeg, int dayOfYear,
                             double elevM, bool coarseOnly) const;

    std::string cacheDir_;

    CogReader custom10m_;
    CogReader custom100m_;

    mutable std::array<CogReader, 12> chelsaReaders_;
    mutable std::array<std::mutex, 12> initMutexes_;
    mutable std::array<std::atomic<int>, 12> initState_;
};
