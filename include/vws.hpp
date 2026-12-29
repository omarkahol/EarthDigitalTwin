#pragma once

#include "solar_pv_analysis.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <vector>

namespace earth::vws {

struct VwsRequest {
    double latDeg{0.0};
    double lonDeg{0.0};
    double elevM{std::numeric_limits<double>::quiet_NaN()};
    int era5Years{1};
    int endYearHint{2023};
    bool useGroundSensors{false};
    std::string cacheDir{".cache"};
};

struct VwsTimestep {
    std::string timestampUtc;
    int64_t timestampSec{0};
    double ghiWm2{0.0};
    double dniWm2{0.0};
    double dhiWm2{0.0};
    double ghiClearskyWm2{0.0};
    double kc{0.0};
    double ghiStdWm2{0.0};
    double tempC{15.0};
    double tempStdC{0.0};
    double wind10mMs{1.0};
    double wind100mMs{1.4};
    double windDirDeg{0.0};
    double windStdMs{0.5};
    double humidityPct{60.0};
    double pressureHpa{1013.25};
    double precipMmH{0.0};
    double albedo{0.20};
    double beamVis{1.0};
};

struct VwsProvenance {
    std::string archiveSource{"PVGIS-ERA5 (Copernicus C3S)"};
    int archiveStartYear{0};
    int archiveEndYear{0};
    int missingGhiHours{0};
    std::string groundStationSummary{"none"};
    std::string demSource{"AWS Terrarium DEM"};
    std::string climatologySource{"CHELSA v2.1"};
    std::vector<std::string> attributions{
        "Contains modified Copernicus Climate Change Service information (PVGIS-ERA5, EU JRC)",
        "CHELSA v2.1 Climatology",
        "AWS Terrarium Elevation Tiles"};
};

struct VwsSeries {
    double latDeg{0.0};
    double lonDeg{0.0};
    double elevM{0.0};
    double svf{1.0};
    std::array<double, 36> horizonDeg36{};
    double stepHours{1.0};
    VwsProvenance provenance;
    std::vector<VwsTimestep> steps;
};

VwsSeries buildFromSiteData(const pv::SiteData &site,
                            const std::string &groundSummary = "");

pv::SiteData toSiteData(const VwsSeries &series);

VwsSeries buildSyntheticSeries(double latDeg, double lonDeg, double elevM,
                               int numDays = 30);

bool queryVirtualWeatherStation(const VwsRequest &req, VwsSeries &out,
                                std::string *err = nullptr);

bool writeVwsCsv(const std::string &path, const VwsSeries &series,
                 std::string *err = nullptr);

bool writeVwsJson(const std::string &path, const VwsSeries &series,
                  std::string *err = nullptr);

} // namespace earth::vws
