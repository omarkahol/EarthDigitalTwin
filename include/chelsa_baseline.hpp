#pragma once

#include "cog_reader.hpp"

#include <array>
#include <atomic>
#include <cstdint>
#include <mutex>
#include <string>

// CHELSA v2.1 (1 km / 30 arc-sec) monthly 1981-2010 near-surface air
// temperature (tas) climatology baseline. Streams & caches individual GeoTIFF
// strips on demand via CogReader and smoothly interpolates between adjacent
// months by day-of-year. Thread-safe for concurrent sample() calls.
class ChelsaBaseline {
  public:
    explicit ChelsaBaseline(std::string cacheDir = ".cache/baselines/cog");

    // Full 1 km resolution sample (deg C) at (latDeg, lonDeg) for day-of-year
    // (1..366). Falls back smoothly to the 0.5-deg CHELSA coarse overview and
    // then to `15.0 + 20.0 * cos(lat) - 6.5 * elevKm` if offline/nodata.
    double sample(double latDeg, double lonDeg, int dayOfYear,
                  double elevM = 0.0) const;

    // Convenience overload accepting a UTC Unix timestamp.
    double sampleAtTimestamp(double latDeg, double lonDeg,
                             int64_t timestampSec,
                             double elevM = 0.0) const;

    // Fast 0.5-deg global CHELSA overview sample (~1s cold once, ~1ms warm)
    // ideal for 512x256 global grids and thousands of global stations.
    double sampleCoarse(double latDeg, double lonDeg, int dayOfYear,
                        double elevM = 0.0) const;
    double sampleCoarseAtTimestamp(double latDeg, double lonDeg,
                                   int64_t timestampSec,
                                   double elevM = 0.0) const;

    // Convert UTC Unix timestamp to 1-indexed day-of-year (1..366).
    static int dayOfYearFromTimestamp(int64_t timestampSec);

    // Diurnal temperature offset (deg C) relative to daily mean, peaking ~14:30
    // local solar time and attenuated toward poles / polar winter.
    static double diurnalOffsetC(double latDeg, double lonDeg,
                                 int64_t timestampSec, double elevM = 0.0);

    // Sub-grid orographic lapse-rate adjustment (deg C) clamped to [-25, 25].
    static double subgridLapseAdjustmentC(double elevM, double refElevM,
                                          double lapsePerKm = -6.5);

    // Fallback analytic temperature baseline (deg C).
    static double fallbackTempC(double latDeg, double elevM);

    // URL for a specific month (1..12).
    static std::string monthUrl(int month1to12);

  private:
    bool ensureMonthOpen(int idx) const;
    bool sampleMonthC(int monthIndex0to11, double latDeg, double lonDeg,
                      bool coarseOnly, double &outTempC) const;
    double sampleInternal(double latDeg, double lonDeg, int dayOfYear,
                          double elevM, bool coarseOnly) const;

    std::string cacheDir_;
    mutable std::array<CogReader, 12> readers_;
    mutable std::array<std::mutex, 12> initMutexes_;
    mutable std::array<std::atomic<int>, 12> initState_; // 0=uninit, 1=ok, -1=fail
};
