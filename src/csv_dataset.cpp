#include "dataset.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <limits>
#include <string>
#include <utility>
#include <vector>

namespace fs = std::filesystem;

namespace {

std::string trimCopy(const std::string &s) {
    size_t start = 0;
    while (start < s.size() &&
           std::isspace(static_cast<unsigned char>(s[start]))) {
        ++start;
    }
    size_t end = s.size();
    while (end > start &&
           std::isspace(static_cast<unsigned char>(s[end - 1]))) {
        --end;
    }
    return s.substr(start, end - start);
}

std::string toLowerCopy(std::string s) {
    for (char &c : s) {
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    return s;
}

void splitCsvLine(const std::string &line, std::vector<std::string> &outCols) {
    outCols.clear();
    std::string field;
    bool inQuotes = false;
    for (size_t i = 0; i < line.size(); ++i) {
        const char c = line[i];
        if (inQuotes) {
            if (c == '"') {
                if (i + 1 < line.size() && line[i + 1] == '"') {
                    field.push_back('"');
                    ++i;
                } else {
                    inQuotes = false;
                }
            } else {
                field.push_back(c);
            }
        } else {
            if (c == '"') {
                inQuotes = true;
            } else if (c == ',') {
                outCols.push_back(std::move(field));
                field.clear();
            } else if (c != '\r') {
                field.push_back(c);
            }
        }
    }
    outCols.push_back(std::move(field));
}

bool parseDoubleStrict(const std::string &s, double &outVal) {
    const std::string t = trimCopy(s);
    if (t.empty()) return false;
    char *endPtr = nullptr;
    const double v = std::strtod(t.c_str(), &endPtr);
    if (endPtr == t.c_str() || *endPtr != '\0' || !std::isfinite(v)) {
        return false;
    }
    outVal = v;
    return true;
}

int64_t daysFromCivil(int64_t y, unsigned m, unsigned d) {
    y -= (m <= 2) ? 1 : 0;
    const int64_t era = (y >= 0 ? y : y - 399) / 400;
    const unsigned yoe = static_cast<unsigned>(y - era * 400);
    const unsigned doy =
        (153u * (m + (m > 2 ? -3u : 9u)) + 2u) / 5u + d - 1u;
    const unsigned doe = yoe * 365u + yoe / 4u - yoe / 100u + doy;
    return era * 146097 + static_cast<int64_t>(doe) - 719468;
}

void civilFromDays(int64_t z, int &outY, int &outM, int &outD) {
    z += 719468;
    const int64_t era = (z >= 0 ? z : z - 146096) / 146097;
    const unsigned doe = static_cast<unsigned>(z - era * 146097);
    const unsigned yoe =
        (doe - doe / 1460u + doe / 36524u - doe / 146096u) / 365u;
    const int64_t y = static_cast<int64_t>(yoe) + era * 400;
    const unsigned doy = doe - (365u * yoe + yoe / 4u - yoe / 100u);
    const unsigned mp = (5u * doy + 2u) / 153u;
    const unsigned d = doy - (153u * mp + 2u) / 5u + 1u;
    const unsigned m = mp + (mp < 10u ? 3u : -9u);
    outY = static_cast<int>(y + (m <= 2u ? 1 : 0));
    outM = static_cast<int>(m);
    outD = static_cast<int>(d);
}

std::string formatUtcIso8601(int64_t unixSec) {
    int64_t days = unixSec / 86400;
    int64_t rem = unixSec % 86400;
    if (rem < 0) {
        rem += 86400;
        --days;
    }
    int y = 0, mo = 0, d = 0;
    civilFromDays(days, y, mo, d);
    const int hh = static_cast<int>(rem / 3600);
    const int mm = static_cast<int>((rem % 3600) / 60);
    const int ss = static_cast<int>(rem % 60);

    char buf[32];
    std::snprintf(buf, sizeof(buf), "%04d-%02d-%02dT%02d:%02d:%02dZ", y, mo, d,
                  hh, mm, ss);
    return std::string(buf);
}

bool parseTimestampFlexible(const std::string &raw, int64_t &outSec) {
    const std::string s = trimCopy(raw);
    if (s.empty()) return false;

    // Try integer unix timestamp first
    char *endPtr = nullptr;
    const long long val = std::strtoll(s.c_str(), &endPtr, 10);
    if (endPtr != s.c_str() && *endPtr == '\0') {
        outSec = static_cast<int64_t>(val);
        return true;
    }

    // Try ISO-8601 UTC string
    int y = 0, mo = 0, d = 0, hh = 0, mm = 0, ss = 0;
    const int matched =
        std::sscanf(s.c_str(), "%d-%d-%d%*1[T ]%d:%d:%d", &y, &mo, &d, &hh,
                    &mm, &ss);
    if (matched >= 5 && mo >= 1 && mo <= 12 && d >= 1 && d <= 31 && hh >= 0 &&
        hh <= 23 && mm >= 0 && mm <= 59 && ss >= 0 && ss <= 60) {
        const int64_t days = daysFromCivil(y, static_cast<unsigned>(mo),
                                           static_cast<unsigned>(d));
        outSec = days * 86400 + static_cast<int64_t>(hh) * 3600 +
                 static_cast<int64_t>(mm) * 60 + static_cast<int64_t>(ss);
        return true;
    }
    return false;
}

} // namespace

bool exportTimeSeriesCsv(const std::string &outPath,
                         const DatasetDisplayConfig &cfg, double latDeg,
                         double lonDeg, double elevM,
                         const std::string &kernelName, double rangeKm,
                         double timeRangeHours, double nugget, double sill,
                         const std::vector<ExportRow> &rows) {
    if (outPath.empty()) return false;

    const fs::path path(outPath);
    if (path.has_parent_path()) {
        std::error_code ec;
        fs::create_directories(path.parent_path(), ec);
    }

    std::ofstream out(path, std::ios::out | std::ios::trunc);
    if (!out) return false;

    out << std::fixed << std::setprecision(4);
    out << "# dataset_id=" << cfg.id << ", dataset_name=" << cfg.name
        << ", unit=" << cfg.unit << "\n";
    out << "# query_lat_deg=" << latDeg << ", query_lon_deg=" << lonDeg
        << ", query_elev_m=" << elevM << "\n";
    out << "# kernel=" << kernelName << ", range_km=" << rangeKm
        << ", time_range_hours=" << timeRangeHours << ", nugget=" << nugget
        << ", sill=" << sill << "\n";
    bool includeSolarCols = (cfg.id == "solar_ghi");
    if (!includeSolarCols) {
        for (const auto &row : rows) {
            if (row.hasSolarMeta) {
                includeSolarCols = true;
                break;
            }
        }
    }

    out << "timestamp_utc,timestamp_sec,estimate,std_dev,ci95_low,ci95_high,"
           "local_lapse_per_km,n_stations,nearest_km,max_time_gap_min";
    if (includeSolarCols) {
        out << ",clearness_kt,solar_elev_deg,solar_az_deg";
    }
    out << '\n';

    for (const auto &row : rows) {
        out << formatUtcIso8601(row.timestampSec) << ',' << row.timestampSec
            << ',' << row.estimate << ',' << row.stdDev << ',' << row.ci95Low
            << ',' << row.ci95High << ',' << row.localLapsePerKm << ','
            << row.nStations << ',' << row.nearestKm << ','
            << row.maxTimeGapMin;
        if (includeSolarCols) {
            out << ',' << row.clearnessIndex << ',' << row.solarElevDeg << ','
                << row.solarAzDeg;
        }
        out << '\n';
    }

    out.flush();
    return static_cast<bool>(out);
}

bool exportUnifiedSiteCsv(
    const std::string &outPath, double latDeg, double lonDeg, double elevM,
    double svf, const std::vector<double> &horizonDeg36, bool includeSolar,
    bool includeTemp, bool useGroundSensors, const std::string &solarKernel,
    double solarRangeKm, double solarTimeRangeHours, double solarNugget,
    double solarSill, const std::string &tempKernel, double tempRangeKm,
    double tempTimeRangeHours, double tempNugget, double tempSill,
    const std::vector<UnifiedExportRow> &rows,
    const std::string &solarBaselineName, const UnifiedExportExtra *extra) {
    const bool incWind = extra && extra->includeWind;
    const bool incPress = extra && extra->includePressure;
    const bool incHum = extra && extra->includeHumidity;
    const bool incPrecip = extra && extra->includePrecip;
    const bool incClouds = extra && extra->includeClouds;
    if (outPath.empty() || (!includeSolar && !includeTemp && !incWind &&
                            !incPress && !incHum && !incPrecip && !incClouds)) {
        return false;
    }

    const fs::path path(outPath);
    if (path.has_parent_path()) {
        std::error_code ec;
        fs::create_directories(path.parent_path(), ec);
    }

    std::ofstream out(path, std::ios::out | std::ios::trunc);
    if (!out) return false;

    out << std::fixed << std::setprecision(4);
    out << "# dataset_id=unified_site, dataset_name=Unified Site Export\n";
    out << "# query_lat_deg=" << latDeg << ", query_lon_deg=" << lonDeg
        << ", query_elev_m=" << elevM << ", svf=" << svf << "\n";
    out << "# include_solar=" << (includeSolar ? 1 : 0)
        << ", include_temp=" << (includeTemp ? 1 : 0)
        << ", include_wind=" << (incWind ? 1 : 0)
        << ", include_pressure=" << (incPress ? 1 : 0)
        << ", include_humidity=" << (incHum ? 1 : 0)
        << ", include_precip=" << (incPrecip ? 1 : 0)
        << ", include_clouds=" << (incClouds ? 1 : 0)
        << ", use_ground_sensors=" << (useGroundSensors ? 1 : 0) << "\n";
    if (extra) {
        out << "# timezone=" << extra->timezone
            << ", step_sec=" << extra->stepSec
            << ", start_date=" << extra->startDate
            << ", end_date=" << extra->endDate
            << ", generated_utc=" << extra->generatedUtc << "\n";
    }
    if (includeSolar) {
        out << "# solar_kernel=" << solarKernel
            << ", solar_range_km=" << solarRangeKm
            << ", solar_time_range_hours=" << solarTimeRangeHours
            << ", solar_nugget=" << solarNugget
            << ", solar_sill=" << solarSill
            << ", solar_baseline=" << solarBaselineName << "\n";
        if (!horizonDeg36.empty()) {
            out << "# horizon_deg=";
            for (size_t i = 0; i < horizonDeg36.size(); ++i) {
                if (i > 0) out << ';';
                out << horizonDeg36[i];
            }
            out << "\n";
        }
    }
    if (includeTemp) {
        out << "# temp_kernel=" << tempKernel
            << ", temp_range_km=" << tempRangeKm
            << ", temp_time_range_hours=" << tempTimeRangeHours
            << ", temp_nugget=" << tempNugget
            << ", temp_sill=" << tempSill << "\n";
    }
    if (incWind) {
        out << "# wind_kernel=" << extra->windKernel
            << ", wind_range_km=" << extra->windRangeKm
            << ", wind_time_range_hours=" << extra->windTimeRangeHours
            << ", wind_nugget=" << extra->windNugget
            << ", wind_sill=" << extra->windSill << "\n";
    }
    if (incPress) {
        out << "# pressure_kernel=" << extra->pressureKernel
            << ", pressure_range_km=" << extra->pressureRangeKm
            << ", pressure_time_range_hours=" << extra->pressureTimeRangeHours
            << ", pressure_nugget=" << extra->pressureNugget
            << ", pressure_sill=" << extra->pressureSill << "\n";
    }
    if (incHum) {
        out << "# humidity_kernel=" << extra->humidityKernel
            << ", humidity_range_km=" << extra->humidityRangeKm
            << ", humidity_time_range_hours=" << extra->humidityTimeRangeHours
            << ", humidity_nugget=" << extra->humidityNugget
            << ", humidity_sill=" << extra->humiditySill << "\n";
    }
    if (incPrecip) {
        out << "# precip_kernel=" << extra->precipKernel
            << ", precip_range_km=" << extra->precipRangeKm
            << ", precip_time_range_hours=" << extra->precipTimeRangeHours
            << ", precip_nugget=" << extra->precipNugget
            << ", precip_sill=" << extra->precipSill << "\n";
    }
    if (extra) {
        auto emitLoocv = [&](const char *var, const LoocvMetrics &m,
                             const char *unit) {
            if (!m.valid) return;
            out << "# " << var << "_loocv_n=" << m.nEval << ", " << var
                << "_loocv_rmse=" << m.rmse << ", " << var
                << "_loocv_mae=" << m.mae << ", " << var
                << "_loocv_bias=" << m.bias << ", " << var
                << "_loocv_ci95_cov=" << m.ci95Coverage << ", " << var
                << "_loocv_unit=" << unit << "\n";
        };
        if (includeSolar) emitLoocv("solar", extra->solarLoocv, "kt");
        if (includeTemp) emitLoocv("temp", extra->tempLoocv, "degC");
        if (incWind) emitLoocv("wind", extra->windLoocv, "log_ratio");
        if (incPress) emitLoocv("pressure", extra->pressureLoocv, "hPa");
        if (incHum) emitLoocv("humidity", extra->humidityLoocv, "degC_td");
        if (incPrecip) {
            emitLoocv("precip", extra->precipLoocv, "log_rate");
            emitLoocv("precip_occ", extra->precipOccLoocv, "prob");
        }
        if (extra->auditStationsTotal > 0 || extra->auditQcRejectedTotal > 0 ||
            useGroundSensors) {
            out << "# audit_stations_total=" << extra->auditStationsTotal
                << ", audit_qc_rejected_total=" << extra->auditQcRejectedTotal
                << "\n";
        }
    }

    out << "timestamp_utc,timestamp_sec";
    if (includeSolar) {
        out << ",solar_poa_wm2,solar_poa_std_wm2,solar_poa_ci95_low,"
               "solar_poa_ci95_high,solar_poa_baseline_wm2,ghi_wm2,"
               "ghi_baseline_wm2,dni_wm2,dhi_wm2,clearness_kt,kt_std,"
               "solar_elev_deg,solar_az_deg,beam_vis,albedo,"
               "solar_n_stations,solar_nearest_km";
    }
    if (includeTemp) {
        out << ",temp_c,temp_std_c,temp_ci95_low,temp_ci95_high,"
               "temp_baseline_c,temp_n_stations,temp_nearest_km";
    }
    if (incWind) {
        out << ",wind_ms,wind_std_ms,wind_ci95_low,wind_ci95_high,"
               "wind_baseline_ms,wind_n_stations,wind_nearest_km";
    }
    if (incPress) {
        out << ",pressure_mslp_hpa,pressure_station_hpa,pressure_std_hpa,"
               "pressure_ci95_low,pressure_ci95_high,pressure_baseline_hpa,"
               "pressure_n_stations,pressure_nearest_km";
    }
    if (incHum) {
        out << ",rh_pct,rh_std_pct,rh_ci95_low,rh_ci95_high,"
               "dew_point_c,vpd_hpa,humidity_baseline_rh,"
               "humidity_n_stations,humidity_nearest_km";
    }
    if (incPrecip) {
        out << ",precip_mmh,precip_std_mmh,precip_ci95_low,precip_ci95_high,"
               "precip_pop,precip_baseline_mmh,"
               "precip_n_stations,precip_nearest_km";
    }
    if (incClouds) {
        out << ",cloud_total_pct,cloud_low_pct,cloud_mid_pct,cloud_high_pct";
    }
    out << "\n";

    for (const auto &r : rows) {
        out << formatUtcIso8601(r.timestampSec) << ',' << r.timestampSec;
        if (includeSolar) {
            out << ',' << r.solarPoaWm2 << ',' << r.solarPoaStdWm2 << ','
                << r.solarPoaCi95Low << ',' << r.solarPoaCi95High << ','
                << r.solarPoaBaselineWm2 << ',' << r.ghiWm2 << ','
                << r.ghiBaselineWm2 << ',' << r.dniWm2 << ',' << r.dhiWm2
                << ',' << r.clearnessKt << ',' << r.ktStd << ','
                << r.solarElevDeg << ',' << r.solarAzDeg << ',' << r.beamVis
                << ',' << r.albedo << ',' << r.solarNStations << ','
                << r.solarNearestKm;
        }
        if (includeTemp) {
            out << ',' << r.tempC << ',' << r.tempStdC << ','
                << r.tempCi95Low << ',' << r.tempCi95High << ','
                << r.tempBaselineC << ',' << r.tempNStations << ','
                << r.tempNearestKm;
        }
        if (incWind) {
            out << ',' << r.windMs << ',' << r.windStdMs << ','
                << r.windCi95Low << ',' << r.windCi95High << ','
                << r.windBaselineMs << ',' << r.windNStations << ','
                << r.windNearestKm;
        }
        if (incPress) {
            out << ',' << r.pressureMslpHpa << ',' << r.pressureStationHpa << ','
                << r.pressureStdHpa << ',' << r.pressureCi95Low << ','
                << r.pressureCi95High << ',' << r.pressureBaselineHpa << ','
                << r.pressureNStations << ',' << r.pressureNearestKm;
        }
        if (incHum) {
            out << ',' << r.rhPct << ',' << r.rhStdPct << ','
                << r.rhCi95Low << ',' << r.rhCi95High << ','
                << r.dewPointC << ',' << r.vpdHpa << ','
                << r.humidityBaselineRh << ',' << r.humidityNStations << ','
                << r.humidityNearestKm;
        }
        if (incPrecip) {
            out << ',' << r.precipMmH << ',' << r.precipStdMmH << ','
                << r.precipCi95Low << ',' << r.precipCi95High << ','
                << r.precipPop << ',' << r.precipBaselineMmH << ','
                << r.precipNStations << ',' << r.precipNearestKm;
        }
        if (incClouds) {
            out << ',' << r.cloudTotalPct << ',' << r.cloudLowPct << ','
                << r.cloudMidPct << ',' << r.cloudHighPct;
        }
        out << '\n';
    }

    out.flush();
    return static_cast<bool>(out);
}

DatasetDisplayConfig CsvDataset::defaultConfig() {
    DatasetDisplayConfig cfg;
    cfg.id = "custom_csv";
    cfg.name = "Custom CSV Dataset";
    cfg.unit = "";
    cfg.minVal = 0.0;
    cfg.maxVal = 0.0; // auto-range on load when minVal >= maxVal
    cfg.uncertaintyFadeScale = 5.0;
    cfg.useElevationPrior = false;
    cfg.priorLapsePerKm = 0.0;
    cfg.priorLapseStdPerKm = 4.0;
    cfg.useLatitudeBaseline = false;
    return cfg;
}

CsvDataset::CsvDataset(std::string filePath, DatasetDisplayConfig cfg)
    : filePath_(std::move(filePath)), cfg_(std::move(cfg)) {
    if (cfg_.name == "Custom CSV Dataset" && !filePath_.empty()) {
        cfg_.name = fs::path(filePath_).filename().string();
    }
}

bool CsvDataset::fetchOrUpdate(const std::string & /*cacheDir*/) {
    std::ifstream in(filePath_);
    if (!in) return false;

    int idxLat = 0;
    int idxLon = 1;
    int idxVal = 2;
    int idxElev = -1;
    int idxStation = -1;
    int idxTime = -1;

    bool columnsResolved = false;
    std::vector<DataPoint> parsed;
    std::vector<std::string> cols;
    cols.reserve(16);

    double minV = std::numeric_limits<double>::infinity();
    double maxV = -std::numeric_limits<double>::infinity();
    size_t rowIdx = 0;

    std::string line;
    bool firstLine = true;
    while (std::getline(in, line)) {
        // Strip UTF-8 BOM if present on the first line
        if (firstLine) {
            firstLine = false;
            if (line.size() >= 3 &&
                static_cast<unsigned char>(line[0]) == 0xEF &&
                static_cast<unsigned char>(line[1]) == 0xBB &&
                static_cast<unsigned char>(line[2]) == 0xBF) {
                line.erase(0, 3);
            }
        }

        const std::string trimmed = trimCopy(line);
        if (trimmed.empty() || trimmed[0] == '#') continue;

        splitCsvLine(line, cols);
        if (cols.size() < 3) continue;

        if (!columnsResolved) {
            // Check if this row is a header row by matching known column names
            int hLat = -1, hLon = -1, hVal = -1, hElev = -1, hStation = -1,
                hTime = -1;
            for (size_t i = 0; i < cols.size(); ++i) {
                const std::string key = toLowerCopy(trimCopy(cols[i]));
                if (key == "lat" || key == "latitude" || key == "lat_deg") {
                    hLat = static_cast<int>(i);
                } else if (key == "lon" || key == "lng" || key == "longitude" ||
                           key == "lon_deg") {
                    hLon = static_cast<int>(i);
                } else if (key == "value" || key == "val" || key == "temp" ||
                           key == "temp_c" || key == "measurement" ||
                           key == "z") {
                    hVal = static_cast<int>(i);
                } else if (key == "elevation" || key == "elev" ||
                           key == "elevation_m" || key == "alt" ||
                           key == "altitude" || key == "altitude_m") {
                    hElev = static_cast<int>(i);
                } else if (key == "station_id" || key == "station" ||
                           key == "id" || key == "name" || key == "label") {
                    hStation = static_cast<int>(i);
                } else if (key == "timestamp" || key == "timestamp_sec" ||
                           key == "time" || key == "observation_time" ||
                           key == "valid") {
                    hTime = static_cast<int>(i);
                }
            }

            columnsResolved = true;
            if (hLat >= 0 && hLon >= 0 && hVal >= 0) {
                idxLat = hLat;
                idxLon = hLon;
                idxVal = hVal;
                idxElev = hElev;
                idxStation = hStation;
                idxTime = hTime;
                continue; // Header row consumed
            }

            // Headerless fallback: `lat,lon,value[,elevation]`
            double tLat = 0.0, tLon = 0.0, tVal = 0.0;
            if (!parseDoubleStrict(cols[0], tLat) ||
                !parseDoubleStrict(cols[1], tLon) ||
                !parseDoubleStrict(cols[2], tVal)) {
                // Unrecognized header row, skip it and assume positional cols
                idxElev = (cols.size() >= 4) ? 3 : -1;
                continue;
            }
            idxLat = 0;
            idxLon = 1;
            idxVal = 2;
            idxElev = (cols.size() >= 4) ? 3 : -1;
        }

        const int maxReq = std::max({idxLat, idxLon, idxVal});
        if (static_cast<int>(cols.size()) <= maxReq) continue;

        double lat = 0.0, lon = 0.0, val = 0.0;
        if (!parseDoubleStrict(cols[idxLat], lat)) continue;
        if (!parseDoubleStrict(cols[idxLon], lon)) continue;
        if (!parseDoubleStrict(cols[idxVal], val)) continue;
        if (lat < -90.0 || lat > 90.0 || lon < -180.0 || lon > 180.0) continue;

        double elev = 0.0;
        if (idxElev >= 0 && static_cast<int>(cols.size()) > idxElev) {
            parseDoubleStrict(cols[idxElev], elev);
        }

        int64_t tsSec = 0;
        if (idxTime >= 0 && static_cast<int>(cols.size()) > idxTime) {
            parseTimestampFlexible(cols[idxTime], tsSec);
        }

        DataPoint dp;
        if (idxStation >= 0 && static_cast<int>(cols.size()) > idxStation) {
            dp.stationId = trimCopy(cols[idxStation]);
        }
        if (dp.stationId.empty()) {
            dp.stationId = "row_" + std::to_string(rowIdx);
        }
        dp.latDeg = lat;
        dp.lonDeg = lon;
        dp.elevationM = elev;
        dp.value = val;
        dp.timestampSec = tsSec;

        minV = std::min(minV, val);
        maxV = std::max(maxV, val);
        parsed.push_back(std::move(dp));
        ++rowIdx;
    }

    if (parsed.empty()) return false;

    points_ = std::move(parsed);
    if (cfg_.minVal >= cfg_.maxVal && std::isfinite(minV) &&
        std::isfinite(maxV)) {
        cfg_.minVal = minV;
        cfg_.maxVal = (maxV > minV) ? maxV : (minV + 1.0);
    }
    return true;
}
