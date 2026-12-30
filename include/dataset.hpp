#pragma once

#include "kriging.hpp"

#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <vector>

struct DataPoint {
    std::string stationId;
    double latDeg{0.0};
    double lonDeg{0.0};
    double elevationM{0.0};
    double value{0.0};
    int64_t timestampSec{0};
    double noiseVar{0.0};
    uint8_t qualityTier{2};
};

struct DatasetDisplayConfig {
    std::string id;
    std::string name;
    std::string unit;
    double minVal{-30.0};
    double maxVal{45.0};
    double uncertaintyFadeScale{5.0};
    bool useElevationPrior{true};
    double priorLapsePerKm{-6.5};
    double priorLapseStdPerKm{4.0};
    bool useLatitudeBaseline{true};
};

struct ExportRow {
    int64_t timestampSec{0};
    double estimate{0.0};
    double stdDev{0.0};
    double ci95Low{0.0};
    double ci95High{0.0};
    double localLapsePerKm{0.0};
    int nStations{0};
    double nearestKm{0.0};
    double maxTimeGapMin{0.0};
    double clearnessIndex{-1.0};
    double solarElevDeg{0.0};
    double solarAzDeg{0.0};
    bool hasSolarMeta{false};
};

class IDataset {
  public:
    virtual ~IDataset() = default;

    virtual const DatasetDisplayConfig &displayConfig() const = 0;

    // Fetches or refreshes observations using cacheDir for disk caching.
    // Returns true if valid points were loaded (from network or cache).
    virtual bool fetchOrUpdate(const std::string &cacheDir) = 0;

    virtual const std::vector<DataPoint> &points() const = 0;

    virtual bool supportsHistory() const { return false; }

    virtual bool fetchStationHistory(
        const std::vector<std::string> &stationIds,
        int64_t startUtc,
        int64_t endUtc,
        const std::string &cacheDir,
        std::vector<DataPoint> &outHistory,
        std::function<void(float)> progressCb = nullptr) {
        (void)stationIds;
        (void)startUtc;
        (void)endUtc;
        (void)cacheDir;
        (void)outHistory;
        (void)progressCb;
        return false;
    }

    virtual bool supportsViewportRefinement() const { return false; }

    virtual bool fetchViewportGrid(double /*minLat*/, double /*maxLat*/,
                                   double /*minLon*/, double /*maxLon*/,
                                   const std::string & /*cacheDir*/,
                                   std::vector<DataPoint> & /*outPoints*/) {
        return false;
    }

    virtual bool fetchLocalPointHistory(
        double /*latDeg*/, double /*lonDeg*/,
        int64_t /*startUtc*/, int64_t /*endUtc*/,
        const std::string & /*cacheDir*/,
        std::vector<DataPoint> & /*outHistory*/,
        std::function<void(float)> /*progressCb*/ = nullptr) {
        return false;
    }
};

// Exports an interpolated time-series with metadata comments and CSV columns.
bool exportTimeSeriesCsv(
    const std::string &outPath,
    const DatasetDisplayConfig &cfg,
    double latDeg,
    double lonDeg,
    double elevM,
    const std::string &kernelName,
    double rangeKm,
    double timeRangeHours,
    double nugget,
    double sill,
    const std::vector<ExportRow> &rows);

struct UnifiedExportRow {
    int64_t timestampSec{0};
    // Solar
    double solarPoaWm2{0.0};
    double solarPoaStdWm2{0.0};
    double solarPoaCi95Low{0.0};
    double solarPoaCi95High{0.0};
    double solarPoaBaselineWm2{0.0};
    double ghiWm2{0.0};
    double ghiBaselineWm2{0.0};
    double dniWm2{0.0};
    double dhiWm2{0.0};
    double clearnessKt{0.0};
    double ktStd{0.0};
    double solarElevDeg{0.0};
    double solarAzDeg{0.0};
    double beamVis{0.0};
    double albedo{0.20};
    int solarNStations{0};
    double solarNearestKm{-1.0};
    // Temperature
    double tempC{0.0};
    double tempStdC{0.0};
    double tempCi95Low{0.0};
    double tempCi95High{0.0};
    double tempBaselineC{0.0};
    int tempNStations{0};
    double tempNearestKm{-1.0};
    // Wind
    double windMs{0.0};
    double windStdMs{0.0};
    double windCi95Low{0.0};
    double windCi95High{0.0};
    double windBaselineMs{0.0};
    int windNStations{0};
    double windNearestKm{-1.0};
    // Pressure
    double pressureMslpHpa{1013.25};
    double pressureStationHpa{1013.25};
    double pressureStdHpa{0.0};
    double pressureCi95Low{1013.25};
    double pressureCi95High{1013.25};
    double pressureBaselineHpa{1013.25};
    int pressureNStations{0};
    double pressureNearestKm{-1.0};
    // Humidity
    double rhPct{50.0};
    double rhStdPct{0.0};
    double rhCi95Low{0.0};
    double rhCi95High{100.0};
    double dewPointC{0.0};
    double vpdHpa{0.0};
    double humidityBaselineRh{50.0};
    int humidityNStations{0};
    double humidityNearestKm{-1.0};
    // Precipitation
    double precipMmH{0.0};
    double precipStdMmH{0.0};
    double precipCi95Low{0.0};
    double precipCi95High{0.0};
    double precipPop{0.0};
    double precipBaselineMmH{0.0};
    int precipNStations{0};
    double precipNearestKm{-1.0};
    // Clouds
    double cloudTotalPct{0.0};
    double cloudLowPct{0.0};
    double cloudMidPct{0.0};
    double cloudHighPct{0.0};
};

struct UnifiedExportExtra {
    bool includeWind{false};
    bool includePressure{false};
    bool includeHumidity{false};
    bool includePrecip{false};
    bool includeClouds{false};
    std::string timezone{"UTC"};
    int stepSec{3600};
    std::string startDate;
    std::string endDate;
    std::string generatedUtc;
    std::string windKernel{"Matern32"};
    double windRangeKm{100.0};
    double windTimeRangeHours{4.0};
    double windNugget{0.08};
    double windSill{0.5};
    std::string pressureKernel{"Matern32"};
    double pressureRangeKm{650.0};
    double pressureTimeRangeHours{12.0};
    double pressureNugget{0.25};
    double pressureSill{80.0};
    std::string humidityKernel{"Matern32"};
    double humidityRangeKm{180.0};
    double humidityTimeRangeHours{8.0};
    double humidityNugget{0.6};
    double humiditySill{12.0};
    std::string precipKernel{"Exponential"};
    double precipRangeKm{35.0};
    double precipTimeRangeHours{1.0};
    double precipNugget{0.15};
    double precipSill{1.0};

    LoocvMetrics solarLoocv{};
    LoocvMetrics tempLoocv{};
    LoocvMetrics windLoocv{};
    LoocvMetrics pressureLoocv{};
    LoocvMetrics humidityLoocv{};
    LoocvMetrics precipLoocv{};
    LoocvMetrics precipOccLoocv{};
    size_t auditStationsTotal{0};
    size_t auditQcRejectedTotal{0};
};

bool exportUnifiedSiteCsv(
    const std::string &outPath,
    double latDeg,
    double lonDeg,
    double elevM,
    double svf,
    const std::vector<double> &horizonDeg36,
    bool includeSolar,
    bool includeTemp,
    bool useGroundSensors,
    const std::string &solarKernel,
    double solarRangeKm,
    double solarTimeRangeHours,
    double solarNugget,
    double solarSill,
    const std::string &tempKernel,
    double tempRangeKm,
    double tempTimeRangeHours,
    double tempNugget,
    double tempSill,
    const std::vector<UnifiedExportRow> &rows,
    const std::string &solarBaselineName = "cloud_nwp",
    const UnifiedExportExtra *extra = nullptr);

// Live global METAR surface air temperature dataset (Aviation Weather Center)
// with historical station time-series via Iowa Environmental Mesonet (IEM).
class MetarTempDataset : public IDataset {
  public:
    MetarTempDataset();

    const DatasetDisplayConfig &displayConfig() const override { return cfg_; }
    bool fetchOrUpdate(const std::string &cacheDir) override;
    const std::vector<DataPoint> &points() const override { return points_; }
    bool supportsHistory() const override { return true; }

    bool fetchStationHistory(
        const std::vector<std::string> &stationIds,
        int64_t startUtc,
        int64_t endUtc,
        const std::string &cacheDir,
        std::vector<DataPoint> &outHistory,
        std::function<void(float)> progressCb = nullptr) override;

  private:
    DatasetDisplayConfig cfg_;
    std::vector<DataPoint> points_;
};

// Generic local CSV dataset supporting `lat,lon,value[,elevation]` columns
// (plus optional `station_id` and `timestamp` columns).
class CsvDataset : public IDataset {
  public:
    explicit CsvDataset(std::string filePath,
                        DatasetDisplayConfig cfg = defaultConfig());

    const DatasetDisplayConfig &displayConfig() const override { return cfg_; }
    bool fetchOrUpdate(const std::string &cacheDir) override;
    const std::vector<DataPoint> &points() const override { return points_; }

    const std::string &filePath() const { return filePath_; }
    static DatasetDisplayConfig defaultConfig();

  private:
    std::string filePath_;
    DatasetDisplayConfig cfg_;
    std::vector<DataPoint> points_;
};
