#pragma once

#include <atomic>
#include <cstdint>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

enum class DynamicalSource : uint8_t {
    None = 0,
    BrightSky = 1,
    NoaaGfs = 2,
    NasaPower = 3
};

const char *dynamicalSourceName(DynamicalSource src);

enum class DynamicalVar : uint8_t {
    Temperature = 0,
    DewPoint = 1,
    WindLogSpeed = 2,
    PressureMslp = 3,
    PrecipLogRate = 4
};

struct DynamicalSample {
    int64_t timestampSec{0};
    double tempC{0.0};
    double dewPointC{0.0};
    double windMs{0.0};
    double pressureMslpHpa{1013.25};
    double precipMmH{0.0};
    double stationDistKm{-1.0};
    DynamicalSource source{DynamicalSource::None};
    bool hasTemp{false};
    bool hasDewPoint{false};
    bool hasWind{false};
    bool hasPressure{false};
    bool hasPrecip{false};
    bool valid{false};
};

// Window time-means of a DynamicalSample series used to extract zero-mean
// hourly synoptic anomalies (L1(t) - mean(L1)) without injecting coarse-grid
// elevation or microclimate bias into 1 km L0 climatologies.
struct DynamicalSeriesMeans {
    double tempC{0.0};
    double dewPointC{0.0};
    double windLogSpeed{0.0};
    double pressureMslpHpa{1013.25};
    double precipLogRate{0.0};
    bool hasTemp{false};
    bool hasDewPoint{false};
    bool hasWind{false};
    bool hasPressure{false};
    bool hasPrecip{false};
};

// Global commercial-safe Level-1 dynamical/observational hourly baseline with
// zero-key multi-source priority:
//   1. DWD BrightSky (api.brightsky.dev, CC BY 4.0, < 50 km default)
//   2. NOAA GFS via PacIOOS ERDDAP ncep_global_lon180 (public domain, live +
//      recent 5 days + forecast + stitching trailing NASA POWER -999 hours)
//   3. NASA POWER MERRA-2 / GEOS-IT hourly point API (public domain,
//      historical > 3 days)
// Disk-cached under `.cache/data/dynamical/` with graceful offline fallback.
// Thread-safe for concurrent historical and non-blocking live queries.
class DynamicalBaseline {
  public:
    explicit DynamicalBaseline(
        std::string cacheDir = ".cache/data/dynamical",
        int maxDistMeters = 50000);
    ~DynamicalBaseline();

    DynamicalBaseline(const DynamicalBaseline &) = delete;
    DynamicalBaseline &operator=(const DynamicalBaseline &) = delete;

    // Parses a DWD BrightSky /weather JSON response into a time-sorted hourly
    // DynamicalSample series (converting wind_speed from km/h to m/s).
    // When maxDistMeters > 0 and nearest source exceeds maxDistMeters, returns
    // false and leaves outSeries empty.
    static bool parseBrightSkyJson(const std::string &jsonBody,
                                   std::vector<DynamicalSample> &outSeries,
                                   double *outMinDistKm = nullptr,
                                   int maxDistMeters = 0);

    // Parses a NASA POWER hourly point JSON response (T2M, T2MDEW, WS10M, PS,
    // PRECTOTCORR), filtering -999 fill values and reducing surface pressure PS
    // (kPa) to MSLP (hPa) via WMO hypsometry using geometry.coordinates[2].
    static bool parseNasaPowerJson(const std::string &jsonBody, double latDeg,
                                   std::vector<DynamicalSample> &outSeries);

    // Parses a PacIOOS ERDDAP ncep_global_lon180 CSV response (tmp2m [K],
    // rh2m [%], ugrd10m/vgrd10m [m/s], prmslmsl [Pa], pratesfc [kg/m2/s]).
    static bool parseNoaaGfsCsv(const std::string &csvBody,
                                std::vector<DynamicalSample> &outSeries);

    // Stitches a primary series (e.g. hourly NASA POWER) with a fallback series
    // (e.g. 3-hourly NOAA GFS), keeping primary wherever available and filling
    // uncovered leading/trailing timestamps from fallback.
    static std::vector<DynamicalSample> stitchSeries(
        const std::vector<DynamicalSample> &primary,
        const std::vector<DynamicalSample> &fallback,
        int64_t primaryPriorityPadSec = 3600);

    // Computes time-means of valid variables across a DynamicalSample series.
    static DynamicalSeriesMeans computeSeriesMeans(
        const std::vector<DynamicalSample> &series);

    // Extracts the zero-mean synoptic anomaly L1(t) - mean(L1) for `var`.
    static bool extractSynopticAnomaly(const DynamicalSample &sample,
                                       const DynamicalSeriesMeans &means,
                                       DynamicalVar var, double &outAnomaly);

    // Linearly interpolates a sorted DynamicalSample series at tsSec.
    // Returns valid=false if series is empty or gap exceeds maxGapSec.
    static DynamicalSample interpolateSeries(
        const std::vector<DynamicalSample> &series, int64_t tsSec,
        int64_t maxGapSec = 3 * 3600);

    // Synchronous historical lookup for (latDeg, lonDeg, [startUtc, endUtc])
    // using BrightSky (< maxDistMeters) -> NASA POWER (> 3 days) + NOAA GFS
    // (recent 5 days / forecast / trailing stitch), with disk caching.
    // Returns false (graceful fallback) when offline and uncached.
    bool fetchHistoricalSeries(double latDeg, double lonDeg, int64_t startUtc,
                               int64_t endUtc,
                               std::vector<DynamicalSample> &outSeries) const;

    // Non-blocking live sample for inspectThread / live overlay.
    // Returns cached/disk sample immediately if available; otherwise triggers
    // a background fetch (BrightSky < 50 km -> NOAA GFS) and returns
    // valid=false until ready.
    DynamicalSample sampleLive(double latDeg, double lonDeg,
                               int64_t tsSec) const;

    // Non-blocking live synoptic anomaly L1(t) - mean(L1) over the cached live
    // window. Triggers background fetch and returns false if not yet cached.
    bool sampleLiveAnomaly(double latDeg, double lonDeg, int64_t tsSec,
                           DynamicalVar var, double &outAnomaly) const;

    int maxDistMeters() const { return maxDistMeters_; }
    const std::string &cacheDir() const { return cacheDir_; }

  private:
    struct CachedSeries {
        std::vector<DynamicalSample> series;
        DynamicalSeriesMeans means;
        bool negative{false};
        int64_t fetchedAtSec{0};
    };

    static std::string formatUtcDate(int64_t tsSec);
    static std::string formatUtcDateCompact(int64_t tsSec);
    static std::string formatUtcIso(int64_t tsSec);
    static int64_t parseIsoUtcTimestamp(const std::string &iso);
    static int64_t parsePowerUtcTimestamp(const std::string &ymdhh);

    std::string buildBrightSkyUrl(double latDeg, double lonDeg,
                                  const std::string &startDate,
                                  const std::string &endDate) const;
    static std::string buildNasaPowerUrl(double latDeg, double lonDeg,
                                         const std::string &startCompact,
                                         const std::string &endCompact);
    static std::string buildNoaaGfsUrl(double latDeg, double lonDeg,
                                       int64_t startUtc, int64_t endUtc);

    std::string buildCachePath(const std::string &key,
                               const char *ext = ".json") const;
    std::string makeBrightSkyKey(double latDeg, double lonDeg,
                                 const std::string &startDate,
                                 const std::string &endDate,
                                 double gridStepDeg) const;
    std::string makeBrightSkyNegKey(double latDeg, double lonDeg) const;
    static std::string makePowerKey(double latDeg, double lonDeg,
                                    const std::string &startCompact,
                                    const std::string &endCompact);
    static std::string makeGfsKey(double latDeg, double lonDeg,
                                  const std::string &startDate,
                                  const std::string &endDate);

    bool isBrightSkyKnownNegative(double latDeg, double lonDeg) const;
    void markBrightSkyNegative(double latDeg, double lonDeg) const;
    bool fetchBrightSkySeries(double latDeg, double lonDeg, int64_t startUtc,
                              int64_t endUtc, double gridStepDeg,
                              std::vector<DynamicalSample> &outSeries) const;
    bool fetchNasaPowerSeries(double latDeg, double lonDeg, int64_t startUtc,
                              int64_t endUtc,
                              std::vector<DynamicalSample> &outSeries) const;
    bool fetchNoaaGfsSeries(double latDeg, double lonDeg, int64_t startUtc,
                            int64_t endUtc,
                            std::vector<DynamicalSample> &outSeries) const;

    std::string cacheDir_;
    int maxDistMeters_{50000};

    mutable std::mutex cacheMutex_;
    mutable std::unordered_map<std::string, CachedSeries> memCache_;
    mutable std::unordered_map<std::string, bool> inFlightKeys_;

    struct BgFetchTask {
        std::thread thread;
        std::shared_ptr<std::atomic<bool>> done;
    };
    mutable std::mutex threadMutex_;
    mutable std::vector<BgFetchTask> bgThreads_;
    mutable std::atomic<int> activeBgFetches_{0};
    std::atomic<bool> shuttingDown_{false};
};
