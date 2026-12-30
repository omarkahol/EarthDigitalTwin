#pragma once

#include <atomic>
#include <cstdint>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

struct DynamicalSample {
    int64_t timestampSec{0};
    double tempC{0.0};
    double dewPointC{0.0};
    double windMs{0.0};
    double pressureMslpHpa{1013.25};
    double precipMmH{0.0};
    double stationDistKm{-1.0};
    bool hasTemp{false};
    bool hasDewPoint{false};
    bool hasWind{false};
    bool hasPressure{false};
    bool hasPrecip{false};
    bool valid{false};
};

// Commercial-safe Level-1 dynamical/observational hourly baseline backed by
// DWD BrightSky (api.brightsky.dev, CC BY 4.0, zero API key) with disk caching
// under `.cache/data/dynamical/` and graceful offline/out-of-coverage fallback.
// Thread-safe for concurrent historical and non-blocking live queries.
class DynamicalBaseline {
  public:
    explicit DynamicalBaseline(
        std::string cacheDir = ".cache/data/dynamical",
        int maxDistMeters = 250000);
    ~DynamicalBaseline();

    DynamicalBaseline(const DynamicalBaseline &) = delete;
    DynamicalBaseline &operator=(const DynamicalBaseline &) = delete;

    // Parses a DWD BrightSky /weather JSON response into a time-sorted hourly
    // DynamicalSample series (converting wind_speed from km/h to m/s).
    static bool parseBrightSkyJson(const std::string &jsonBody,
                                   std::vector<DynamicalSample> &outSeries,
                                   double *outMinDistKm = nullptr);

    // Linearly interpolates a sorted DynamicalSample series at tsSec.
    // Returns valid=false if series is empty or gap exceeds maxGapSec.
    static DynamicalSample interpolateSeries(
        const std::vector<DynamicalSample> &series, int64_t tsSec,
        int64_t maxGapSec = 3 * 3600);

    // Synchronous historical lookup for (latDeg, lonDeg, [startUtc, endUtc])
    // with disk caching and negative-coverage memoization.
    // Returns false (graceful fallback) when offline or outside DWD coverage.
    bool fetchHistoricalSeries(double latDeg, double lonDeg, int64_t startUtc,
                               int64_t endUtc,
                               std::vector<DynamicalSample> &outSeries) const;

    // Non-blocking live sample for inspectThread / live overlay.
    // Returns cached/disk sample immediately if available; otherwise triggers
    // a background fetch and returns valid=false until ready.
    DynamicalSample sampleLive(double latDeg, double lonDeg,
                               int64_t tsSec) const;

    int maxDistMeters() const { return maxDistMeters_; }
    const std::string &cacheDir() const { return cacheDir_; }

  private:
    struct CachedSeries {
        std::vector<DynamicalSample> series;
        bool negative{false};
        int64_t fetchedAtSec{0};
    };

    static std::string formatUtcDate(int64_t tsSec);
    static int64_t parseIsoUtcTimestamp(const std::string &iso);
    std::string buildUrl(double latDeg, double lonDeg,
                         const std::string &startDate,
                         const std::string &endDate) const;
    std::string buildCachePath(const std::string &key) const;
    std::string makeKey(double latDeg, double lonDeg,
                        const std::string &startDate,
                        const std::string &endDate, double gridStepDeg) const;

    std::string cacheDir_;
    int maxDistMeters_{0};

    mutable std::mutex cacheMutex_;
    mutable std::unordered_map<std::string, CachedSeries> memCache_;
    mutable std::unordered_map<std::string, bool> inFlightKeys_;

    mutable std::mutex threadMutex_;
    mutable std::vector<std::thread> bgThreads_;
    std::atomic<bool> shuttingDown_{false};
};
