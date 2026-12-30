#include "madis_provider.hpp"

#include "http_utils.hpp"
#include "netcdf3_reader.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <ctime>
#include <filesystem>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

namespace fs = std::filesystem;

namespace {

constexpr double kFillThreshold = 1e30;
constexpr double kKelvinOffset = 273.15;

bool isValidScalar(double v, const Nc3Var *var) {
    if (!std::isfinite(v)) return false;
    if (std::fabs(v) > kFillThreshold) return false;
    if (var && var->fillValue.has_value()) {
        const double fv = *var->fillValue;
        const double tol = 1e-3 * std::max(1.0, std::fabs(fv));
        if (std::fabs(v - fv) <= tol) return false;
    }
    return true;
}

bool passesDdQc(const Netcdf3Reader &nc, const Nc3Var *ddVar, size_t recIdx) {
    if (!ddVar) return true;
    const auto flag = nc.readRecordByte(*ddVar, recIdx);
    if (!flag.has_value()) return true;
    const char c = *flag;
    return c != 'X' && c != 'B';
}

// Parses YYYYMMDD_HHMM.gz filenames from an Apache directory index HTML page.
std::vector<std::string> parseMadisDirectoryListing(const std::string &html) {
    std::vector<std::string> files;
    size_t pos = 0;
    while ((pos = html.find("href=\"", pos)) != std::string::npos) {
        pos += 6;
        const size_t end = html.find('"', pos);
        if (end == std::string::npos) break;
        const size_t len = end - pos;
        // Expected format: YYYYMMDD_HHMM.gz (16 chars)
        if (len == 16 && html.compare(pos + 13, 3, ".gz") == 0 &&
            html[pos + 8] == '_') {
            bool digitsOk = true;
            for (size_t i = 0; i < 8 && digitsOk; ++i) {
                if (!std::isdigit(static_cast<unsigned char>(html[pos + i]))) {
                    digitsOk = false;
                }
            }
            for (size_t i = 9; i < 13 && digitsOk; ++i) {
                if (!std::isdigit(static_cast<unsigned char>(html[pos + i]))) {
                    digitsOk = false;
                }
            }
            if (digitsOk) {
                files.emplace_back(html, pos, len);
            }
        }
        pos = end + 1;
    }
    std::sort(files.begin(), files.end());
    files.erase(std::unique(files.begin(), files.end()), files.end());
    return files;
}

// Converts YYYYMMDD_HHMM.gz filename to UTC epoch seconds (returns 0 on failure).
int64_t parseFilenameUtc(const std::string &fname) {
    if (fname.size() < 13) return 0;
    std::tm tm{};
    try {
        tm.tm_year = std::stoi(fname.substr(0, 4)) - 1900;
        tm.tm_mon = std::stoi(fname.substr(4, 2)) - 1;
        tm.tm_mday = std::stoi(fname.substr(6, 2));
        tm.tm_hour = std::stoi(fname.substr(9, 2));
        tm.tm_min = std::stoi(fname.substr(11, 2));
        tm.tm_sec = 0;
    } catch (...) {
        return 0;
    }
    return static_cast<int64_t>(timegm(&tm));
}

// Selects the most recent completed hourly file. If the newest file corresponds
// to the current in-progress UTC hour (< 50 min old), prefers the preceding
// completed hour so all hourly-reporting stations are present.
std::string selectLatestCompleteFile(const std::vector<std::string> &files) {
    if (files.empty()) return {};
    if (files.size() == 1) return files.back();
    const int64_t nowUtc = static_cast<int64_t>(std::time(nullptr));
    const int64_t newestUtc = parseFilenameUtc(files.back());
    if (newestUtc > 0 && (nowUtc - newestUtc) < 3000) {
        return files[files.size() - 2];
    }
    return files.back();
}

enum class MadisPrecipUnit : uint8_t {
    None = 0,
    MetersPerSec = 1, // mesonet / crn precipRate -> * 3,600,000 mm/h
    MmPerHour = 2,    // hydro precip1hr -> mm/h
    MetersPerHour = 3 // maritime / metar precip1Hour -> * 1000 mm/h
};

enum class MadisSnowUnit : uint8_t {
    None = 0,
    Millimeters = 1, // snow snowDepth -> * 0.1 cm
    Meters = 2       // metar snowCover -> * 100 cm
};

struct MadisFeedConfig {
    std::string displayName;
    std::string cacheKey;
    std::string baseUrl;
    GeoBounds bounds;
    bool global{false};
    VarMask vars{VarMask::Temp};
    ProviderTier providerTier{ProviderTier::RegionalLazy};
    QualityTier qualityTier{QualityTier::OfficialNMHS};
    bool classifyAprsAsCitizen{false};
    long downloadTimeoutSec{30L};
    MadisPrecipUnit precipUnit{MadisPrecipUnit::None};
    MadisSnowUnit snowUnit{MadisSnowUnit::None};
};

class MadisNetcdfProvider final : public IStationProvider {
  public:
    explicit MadisNetcdfProvider(MadisFeedConfig cfg) : cfg_(std::move(cfg)) {}

    std::string name() const override { return cfg_.displayName; }
    GeoBounds bounds() const override { return cfg_.bounds; }
    bool isGlobal() const override { return cfg_.global; }
    VarMask supportedVars() const override { return cfg_.vars; }
    ProviderTier providerTier() const override { return cfg_.providerTier; }
    QualityTier qualityTier() const override { return cfg_.qualityTier; }
    FetchMode fetchMode() const override { return FetchMode::BulkSnapshot; }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        std::error_code ec;
        fs::create_directories(cacheDir, ec);

        const std::string idxPath =
            cacheDir + "/" + cfg_.cacheKey + "_index.html";
        std::string idxHtml;
        if (!http_utils::httpGetCached(cfg_.baseUrl, idxPath, 300, idxHtml,
                                       15L)) {
            return false;
        }

        const auto files = parseMadisDirectoryListing(idxHtml);
        const std::string latestFile = selectLatestCompleteFile(files);
        if (latestFile.empty()) return false;

        const std::string fileUrl = cfg_.baseUrl + latestFile;
        const std::string gzPath =
            cacheDir + "/" + cfg_.cacheKey + "_" + latestFile;
        std::string gzBytes;
        if (!http_utils::httpGetCached(fileUrl, gzPath, 900, gzBytes,
                                       cfg_.downloadTimeoutSec)) {
            return false;
        }

        return parseNetcdfBuffer(gzBytes, out);
    }

    // Exposed helper for direct buffer/file parsing.
    bool parseNetcdfBuffer(const std::string &bytes,
                           std::vector<StationObs> &out) const {
        Netcdf3Reader nc;
        if (!nc.openBuffer(bytes)) return false;

        const uint32_t nRecs = nc.numRecords();
        if (nRecs == 0) return false;

        // Resolve variable pointers once outside the record loop.
        const Nc3Var *vStaId = nc.findVariable("stationId");
        if (!vStaId) vStaId = nc.findVariable("stationName");
        const Nc3Var *vProvider = nc.findVariable("dataProvider");
        const Nc3Var *vLat = nc.findVariable("latitude");
        const Nc3Var *vLon = nc.findVariable("longitude");
        const Nc3Var *vElev = nc.findVariable("elevation");
        const Nc3Var *vTime = nc.findVariable("observationTime");
        if (!vTime) vTime = nc.findVariable("timeObs");

        if (!vStaId || !vLat || !vLon) return false;

        const Nc3Var *vTemp = nc.findVariable("temperature");
        const Nc3Var *vTempDD = nc.findVariable("temperatureDD");
        const Nc3Var *vArchTemp = nc.findVariable("archiveTemperature");
        const Nc3Var *vArchTempDD = nc.findVariable("archiveTemperatureDD");
        const Nc3Var *vArchPrecip = nc.findVariable("archivePrecipAccum1h");
        const Nc3Var *vArchPrecipDD = nc.findVariable("archivePrecipAccum1hDD");
        const Nc3Var *vWind = nc.findVariable("windSpeed");
        const Nc3Var *vWindDD = nc.findVariable("windSpeedDD");
        const Nc3Var *vWindDir = nc.findVariable("windDir");
        const Nc3Var *vWindDirDD = nc.findVariable("windDirDD");
        const Nc3Var *vSolar = nc.findVariable("solarRadiation");
        const Nc3Var *vSolarDD = nc.findVariable("solarRadiationDD");
        const Nc3Var *vSolarQC = nc.findVariable("solarRadiationQC");
        const Nc3Var *vRh = nc.findVariable("relHumidity");
        const Nc3Var *vRhDD = nc.findVariable("relHumidityDD");

        const Nc3Var *vPress = nc.findVariable("seaLevelPressure");
        const Nc3Var *vPressDD = nc.findVariable("seaLevelPressureDD");
        if (!vPress) {
            vPress = nc.findVariable("seaLevelPress");
            vPressDD = nc.findVariable("seaLevelPressDD");
        }

        const Nc3Var *vPrecip = nullptr;
        const Nc3Var *vPrecipDD = nullptr;
        switch (cfg_.precipUnit) {
        case MadisPrecipUnit::MetersPerSec:
            vPrecip = nc.findVariable("precipRate");
            vPrecipDD = nc.findVariable("precipRateDD");
            break;
        case MadisPrecipUnit::MmPerHour:
            vPrecip = nc.findVariable("precip1hr");
            vPrecipDD = nc.findVariable("precip1hrDD");
            break;
        case MadisPrecipUnit::MetersPerHour:
            vPrecip = nc.findVariable("precip1Hour");
            vPrecipDD = nc.findVariable("precip1HourDD");
            break;
        case MadisPrecipUnit::None:
            break;
        }

        const Nc3Var *vSnow = nullptr;
        const Nc3Var *vSnowDD = nullptr;
        switch (cfg_.snowUnit) {
        case MadisSnowUnit::Millimeters:
            vSnow = nc.findVariable("snowDepth");
            vSnowDD = nc.findVariable("snowDepthDD");
            break;
        case MadisSnowUnit::Meters:
            vSnow = nc.findVariable("snowCover");
            vSnowDD = nc.findVariable("snowCoverDD");
            break;
        case MadisSnowUnit::None:
            break;
        }

        const int64_t fallbackNow = static_cast<int64_t>(std::time(nullptr));

        std::unordered_map<std::string, size_t> byStation;
        byStation.reserve(std::min<size_t>(nRecs, 40000u));
        out.reserve(std::min<size_t>(nRecs, 40000u));

        for (uint32_t i = 0; i < nRecs; ++i) {
            const auto latOpt = nc.readRecordDouble(*vLat, i);
            const auto lonOpt = nc.readRecordDouble(*vLon, i);
            if (!latOpt || !lonOpt) continue;
            if (!isValidScalar(*latOpt, vLat) || !isValidScalar(*lonOpt, vLon)) {
                continue;
            }
            const double lat = *latOpt;
            const double lon = *lonOpt;
            if (lat < -90.0 || lat > 90.0 || lon < -180.0 || lon > 180.0) {
                continue;
            }
            if (std::fabs(lat) < 1e-6 && std::fabs(lon) < 1e-6) continue;

            const auto sidOpt = nc.readRecordString(*vStaId, i);
            if (!sidOpt || sidOpt->empty()) continue;

            double elevM = 0.0;
            bool hasElev = false;
            if (vElev) {
                if (const auto eOpt = nc.readRecordDouble(*vElev, i)) {
                    if (isValidScalar(*eOpt, vElev) && *eOpt >= -500.0 &&
                        *eOpt <= 9000.0) {
                        elevM = *eOpt;
                        hasElev = true;
                    }
                }
            }

            int64_t obsTs = fallbackNow;
            if (vTime) {
                if (const auto tOpt = nc.readRecordDouble(*vTime, i)) {
                    if (isValidScalar(*tOpt, vTime) && *tOpt > 946684800.0 &&
                        *tOpt < 4102444800.0) {
                        obsTs = static_cast<int64_t>(*tOpt);
                    }
                }
            }

            StationObs obs;
            obs.stationId = cfg_.cacheKey + ":" + *sidOpt;
            obs.latDeg = lat;
            obs.lonDeg = lon;
            obs.elevationM = elevM;
            obs.hasElevation = hasElev;
            obs.timestampSec = obsTs;
            obs.qualityTier = cfg_.qualityTier;

            if (cfg_.classifyAprsAsCitizen && vProvider) {
                if (const auto dp = nc.readRecordString(*vProvider, i)) {
                    if (*dp == "APRSWXNET" || *dp == "CWOP") {
                        obs.qualityTier = QualityTier::CitizenIoT;
                    }
                }
            }

            bool hasAnyObs = false;

            // Temperature (Kelvin -> Celsius), falling back to archiveTemperature (USCRN)
            if (vTemp && passesDdQc(nc, vTempDD, i)) {
                if (const auto val = nc.readRecordDouble(*vTemp, i)) {
                    if (isValidScalar(*val, vTemp)) {
                        const double tc = *val - kKelvinOffset;
                        if (tc >= -90.0 && tc <= 65.0) {
                            obs.tempC = tc;
                            hasAnyObs = true;
                        }
                    }
                }
            }
            if (!obs.tempC && vArchTemp && passesDdQc(nc, vArchTempDD, i)) {
                if (const auto val = nc.readRecordDouble(*vArchTemp, i)) {
                    if (isValidScalar(*val, vArchTemp)) {
                        const double tc = *val - kKelvinOffset;
                        if (tc >= -90.0 && tc <= 65.0) {
                            obs.tempC = tc;
                            hasAnyObs = true;
                        }
                    }
                }
            }

            // Wind speed (m/s)
            if (vWind && passesDdQc(nc, vWindDD, i)) {
                if (const auto val = nc.readRecordDouble(*vWind, i)) {
                    if (isValidScalar(*val, vWind) && *val >= 0.0 &&
                        *val <= 120.0) {
                        obs.windSpeedMs = *val;
                        hasAnyObs = true;
                    }
                }
            }

            // Wind direction (deg)
            if (vWindDir && passesDdQc(nc, vWindDirDD, i)) {
                if (const auto val = nc.readRecordDouble(*vWindDir, i)) {
                    if (isValidScalar(*val, vWindDir) && *val >= 0.0 &&
                        *val <= 360.0) {
                        obs.windDirDeg = *val;
                    }
                }
            }

            // Solar radiation (W/m^2)
            if (vSolar && passesDdQc(nc, vSolarDD, i)) {
                bool qcOk = true;
                if (vSolarQC) {
                    if (const auto qc = nc.readRecordInt(*vSolarQC, i)) {
                        if (*qc == 3) qcOk = false;
                    }
                }
                if (qcOk) {
                    if (const auto val = nc.readRecordDouble(*vSolar, i)) {
                        if (isValidScalar(*val, vSolar)) {
                            double wm2 = 0.0;
                            int64_t midTs = obsTs;
                            if (normalizeSolarWm2(*val, SolarUnit::Wm2, 0,
                                                  obsTs, wm2, midTs)) {
                                obs.solarWm2 = wm2;
                                obs.solarTimestampSec = midTs;
                                hasAnyObs = true;
                            }
                        }
                    }
                }
            }

            // Relative humidity (%)
            if (vRh && passesDdQc(nc, vRhDD, i)) {
                if (const auto val = nc.readRecordDouble(*vRh, i)) {
                    if (isValidScalar(*val, vRh) && *val >= 0.0 &&
                        *val <= 100.0) {
                        obs.humidityPct = *val;
                        hasAnyObs = true;
                    }
                }
            }

            // Sea-level pressure (Pa -> hPa)
            if (vPress && passesDdQc(nc, vPressDD, i)) {
                if (const auto val = nc.readRecordDouble(*vPress, i)) {
                    if (isValidScalar(*val, vPress)) {
                        const double hpa = *val * 0.01;
                        if (hpa >= 850.0 && hpa <= 1090.0) {
                            obs.pressureHpa = hpa;
                            obs.pressureRef = 1; // PressureRef::Mslp
                            hasAnyObs = true;
                        }
                    }
                }
            }

            // Precipitation (mm/h), falling back to archivePrecipAccum1h (USCRN)
            if (vPrecip && passesDdQc(nc, vPrecipDD, i)) {
                if (const auto val = nc.readRecordDouble(*vPrecip, i)) {
                    if (isValidScalar(*val, vPrecip) && *val >= 0.0) {
                        double mmh = *val;
                        if (cfg_.precipUnit == MadisPrecipUnit::MetersPerSec) {
                            mmh = *val * 3600000.0;
                        } else if (cfg_.precipUnit ==
                                   MadisPrecipUnit::MetersPerHour) {
                            mmh = *val * 1000.0;
                        }
                        if (mmh >= 0.0 && mmh <= 500.0) {
                            obs.precipMmH = mmh;
                            hasAnyObs = true;
                        }
                    }
                }
            }
            if (!obs.precipMmH && vArchPrecip &&
                passesDdQc(nc, vArchPrecipDD, i)) {
                if (const auto val = nc.readRecordDouble(*vArchPrecip, i)) {
                    if (isValidScalar(*val, vArchPrecip) && *val >= 0.0 &&
                        *val <= 500.0) {
                        obs.precipMmH = *val;
                        hasAnyObs = true;
                    }
                }
            }

            // Snow depth / cover (cm)
            if (vSnow && passesDdQc(nc, vSnowDD, i)) {
                if (const auto val = nc.readRecordDouble(*vSnow, i)) {
                    if (isValidScalar(*val, vSnow) && *val >= 0.0) {
                        const double cm =
                            (cfg_.snowUnit == MadisSnowUnit::Millimeters)
                                ? (*val * 0.1)
                                : (*val * 100.0);
                        if (cm >= 0.0 && cm <= 1500.0) {
                            obs.snowCm = cm;
                            hasAnyObs = true;
                        }
                    }
                }
            }

            if (!hasAnyObs) continue;

            // Deduplicate multiple records per station within the hourly file,
            // keeping the latest observationTime while backfilling any missing
            // sensor channel from earlier records in the same hour.
            const auto it = byStation.find(*sidOpt);
            if (it == byStation.end()) {
                byStation.emplace(*sidOpt, out.size());
                out.push_back(std::move(obs));
            } else {
                StationObs &dst = out[it->second];
                if (obs.timestampSec > dst.timestampSec) {
                    if (!obs.tempC && dst.tempC) obs.tempC = dst.tempC;
                    if (!obs.solarWm2 && dst.solarWm2)
                        obs.solarWm2 = dst.solarWm2;
                    if (!obs.windSpeedMs && dst.windSpeedMs)
                        obs.windSpeedMs = dst.windSpeedMs;
                    if (!obs.windDirDeg && dst.windDirDeg)
                        obs.windDirDeg = dst.windDirDeg;
                    if (!obs.humidityPct && dst.humidityPct)
                        obs.humidityPct = dst.humidityPct;
                    if (!obs.pressureHpa && dst.pressureHpa)
                        obs.pressureHpa = dst.pressureHpa;
                    if (!obs.precipMmH && dst.precipMmH)
                        obs.precipMmH = dst.precipMmH;
                    if (!obs.snowCm && dst.snowCm) obs.snowCm = dst.snowCm;
                    dst = std::move(obs);
                } else {
                    if (!dst.tempC && obs.tempC) dst.tempC = obs.tempC;
                    if (!dst.solarWm2 && obs.solarWm2)
                        dst.solarWm2 = obs.solarWm2;
                    if (!dst.windSpeedMs && obs.windSpeedMs)
                        dst.windSpeedMs = obs.windSpeedMs;
                    if (!dst.windDirDeg && obs.windDirDeg)
                        dst.windDirDeg = obs.windDirDeg;
                    if (!dst.humidityPct && obs.humidityPct)
                        dst.humidityPct = obs.humidityPct;
                    if (!dst.pressureHpa && obs.pressureHpa)
                        dst.pressureHpa = obs.pressureHpa;
                    if (!dst.precipMmH && obs.precipMmH)
                        dst.precipMmH = obs.precipMmH;
                    if (!dst.snowCm && obs.snowCm) dst.snowCm = obs.snowCm;
                }
            }
        }

        return !out.empty();
    }

  private:
    MadisFeedConfig cfg_;
};

} // namespace

void registerMadisProviders(StationProviderPool &pool) {
    // 1. NOAA USCRN (ReferencePyranometer, StartupBackbone, ~118 stations)
    pool.addProvider(std::make_shared<MadisNetcdfProvider>(MadisFeedConfig{
        "NOAA MADIS USCRN",
        "madis_crn",
        "https://madis-data.ncep.noaa.gov/madisPublic1/data/LDAD/crn/netCDF/",
        GeoBounds{18.0, 72.0, -170.0, -65.0},
        false,
        VarMask::Temp | VarMask::SolarGhi | VarMask::Wind | VarMask::Humidity |
            VarMask::Precip,
        ProviderTier::StartupBackbone,
        QualityTier::ReferencePyranometer,
        false,
        25L,
        MadisPrecipUnit::MetersPerSec,
        MadisSnowUnit::None,
    }));

    // 2. NOAA MADIS Global Maritime (Buoys & Ships, OfficialNMHS, StartupBackbone)
    pool.addProvider(std::make_shared<MadisNetcdfProvider>(MadisFeedConfig{
        "NOAA MADIS Maritime",
        "madis_maritime",
        "https://madis-data.ncep.noaa.gov/madisPublic1/data/point/maritime/netcdf/",
        GeoBounds{-90.0, 90.0, -180.0, 180.0},
        true,
        VarMask::Temp | VarMask::Wind | VarMask::Pressure | VarMask::Precip,
        ProviderTier::StartupBackbone,
        QualityTier::OfficialNMHS,
        false,
        25L,
        MadisPrecipUnit::MetersPerHour,
        MadisSnowUnit::None,
    }));

    // 3. NOAA MADIS Global METAR (Aviation, OfficialAviation, StartupBackbone)
    pool.addProvider(std::make_shared<MadisNetcdfProvider>(MadisFeedConfig{
        "NOAA MADIS METAR",
        "madis_metar",
        "https://madis-data.ncep.noaa.gov/madisPublic1/data/point/metar/netcdf/",
        GeoBounds{-90.0, 90.0, -180.0, 180.0},
        true,
        VarMask::Temp | VarMask::Wind | VarMask::Pressure | VarMask::Precip |
            VarMask::Snow,
        ProviderTier::StartupBackbone,
        QualityTier::OfficialAviation,
        false,
        25L,
        MadisPrecipUnit::MetersPerHour,
        MadisSnowUnit::Meters,
    }));

    // 4. NOAA MADIS LDAD Mesonet (CWOP, RAWS, DOT, state mesonets w/ Solar GHI)
    // APRSWXNET stations are tagged CitizenIoT so CrowdQC filters indoor sensors.
    pool.addProvider(std::make_shared<MadisNetcdfProvider>(MadisFeedConfig{
        "NOAA MADIS Mesonet",
        "madis_mesonet",
        "https://madis-data.ncep.noaa.gov/madisPublic1/data/LDAD/mesonet/netCDF/",
        GeoBounds{-60.0, 80.0, -180.0, 180.0},
        false,
        VarMask::Temp | VarMask::SolarGhi | VarMask::Wind | VarMask::Humidity |
            VarMask::Pressure | VarMask::Precip,
        ProviderTier::RegionalLazy,
        QualityTier::OfficialAviation,
        true,
        60L,
        MadisPrecipUnit::MetersPerSec,
        MadisSnowUnit::None,
    }));

    // 5. NOAA MADIS LDAD Hydro (Precip gauges, OfficialNMHS, RegionalLazy)
    pool.addProvider(std::make_shared<MadisNetcdfProvider>(MadisFeedConfig{
        "NOAA MADIS Hydro",
        "madis_hydro",
        "https://madis-data.ncep.noaa.gov/madisPublic1/data/LDAD/hydro/netCDF/",
        GeoBounds{15.0, 72.0, -170.0, -52.0},
        false,
        VarMask::Precip,
        ProviderTier::RegionalLazy,
        QualityTier::OfficialNMHS,
        false,
        30L,
        MadisPrecipUnit::MmPerHour,
        MadisSnowUnit::None,
    }));

    // 6. NOAA MADIS LDAD Snow (Snow depth, OfficialNMHS, RegionalLazy)
    pool.addProvider(std::make_shared<MadisNetcdfProvider>(MadisFeedConfig{
        "NOAA MADIS Snow",
        "madis_snow",
        "https://madis-data.ncep.noaa.gov/madisPublic1/data/LDAD/snow/netCDF/",
        GeoBounds{15.0, 72.0, -170.0, -52.0},
        false,
        VarMask::Snow,
        ProviderTier::RegionalLazy,
        QualityTier::OfficialNMHS,
        false,
        25L,
        MadisPrecipUnit::None,
        MadisSnowUnit::Millimeters,
    }));
}
