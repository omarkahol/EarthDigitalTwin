#pragma once

#include "chelsa_baseline.hpp"
#include "cloud_baseline.hpp"
#include "dynamical_baseline.hpp"
#include "elevation.hpp"
#include "humidity_baseline.hpp"
#include "kriging_pipeline.hpp"
#include "precip_baseline.hpp"
#include "pressure_baseline.hpp"
#include "station_provider.hpp"
#include "wind_baseline.hpp"

#include <atomic>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace earth::export_site {

struct SiteExportRequest {
    double latDeg{46.0};
    double lonDeg{11.0};
    double elevM{0.0};
    int64_t startUtc{0};
    int64_t endUtc{0};
    int64_t stepSec{3600};
    std::string startDate; // YYYY-MM-DD
    std::string endDate;   // YYYY-MM-DD
    std::string outDir{"exports"};
    std::string timezone{"UTC"};
    std::string cacheDir{".cache/data"};
    std::string reportScriptPath{"scripts/build_export_report.py"};
    bool useGroundSensors{true};
    bool solarTerrainTilted{true};
    bool solarUseCloudBaseline{true};
    bool includeSolar{true};
    bool includeTemp{true};
    bool includeWind{false};
    bool includePressure{false};
    bool includeHumidity{false};
    bool includePrecip{false};
    bool includeClouds{false};
    bool exportCsv{true};
    bool exportXlsx{false};
    bool exportPdf{false};
};

struct SiteExportServices {
    StationProviderPool *stationPool{nullptr};
    std::shared_ptr<ElevationService> elevation;
    std::shared_ptr<ChelsaBaseline> chelsa;
    std::shared_ptr<WindBaseline> wind;
    std::shared_ptr<PressureBaseline> pressure;
    std::shared_ptr<HumidityBaseline> humidity;
    std::shared_ptr<PrecipBaseline> precip;
    std::shared_ptr<CloudBaseline> cloud;
    std::shared_ptr<DynamicalBaseline> dynamical;
};

struct SiteExportProgress {
    std::atomic<bool> *cancelRequested{nullptr};
    std::function<void(float progress, const std::string &status)> onProgress;
};

struct SiteExportResult {
    bool ok{false};
    bool cancelled{false};
    bool csvWritten{false};
    bool reportOk{true};
    size_t rowCount{0};
    std::string csvPath;
    std::string xlsxPath;
    std::string pdfPath;
    std::string primaryOutputPath;
    std::string statusMessage;
    std::vector<float> previewValues;
    std::string previewLabel;
};

bool parseUtcDateYmd(const char *str, bool endOfDay, int64_t &outUtcSec);

bool exportSiteAuditCsv(const std::filesystem::path &path,
                        const std::vector<StationProvenanceRecord> &stations,
                        const std::vector<QcRejectionRecord> &rejections);

bool runUnifiedSiteExport(const SiteExportRequest &req,
                          const SiteExportServices &services,
                          SiteExportResult &outResult,
                          const SiteExportProgress *progress = nullptr);

} // namespace earth::export_site
