#include "config_providers.hpp"

#include "http_utils.hpp"
#include "mini_json.hpp"

#include <algorithm>
#include <cmath>
#include <ctime>
#include <filesystem>
#include <sstream>

namespace fs = std::filesystem;

namespace {

constexpr int kRegionalTtlSec = 15 * 60;

int64_t parseIso8601Utc(const std::string &s) {
    if (s.size() < 19) return 0;
    std::tm tm{};
    if (std::sscanf(s.c_str(), "%4d-%2d-%2dT%2d:%2d:%2d", &tm.tm_year,
                    &tm.tm_mon, &tm.tm_mday, &tm.tm_hour, &tm.tm_min,
                    &tm.tm_sec) != 6) {
        return 0;
    }
    tm.tm_year -= 1900;
    tm.tm_mon -= 1;
#if defined(_WIN32)
    int64_t utc = static_cast<int64_t>(_mkgmtime(&tm));
#else
    int64_t utc = static_cast<int64_t>(timegm(&tm));
#endif
    // Parse optional trailing timezone offset (+HH:MM, -HH:MM, +HHMM, -HHMM, Z)
    for (size_t i = 19; i < s.size(); ++i) {
        const char c = s[i];
        if (c == 'Z' || c == 'z') break;
        if (c == '+' || c == '-') {
            int tzh = 0, tzm = 0;
            const char *p = s.c_str() + i + 1;
            if (std::strchr(p, ':')) {
                std::sscanf(p, "%d:%d", &tzh, &tzm);
            } else {
                int hhmm = 0;
                if (std::sscanf(p, "%d", &hhmm) == 1) {
                    if (hhmm >= 100) {
                        tzh = hhmm / 100;
                        tzm = hhmm % 100;
                    } else {
                        tzh = hhmm;
                    }
                }
            }
            const int sign = (c == '+') ? 1 : -1;
            utc -= sign * (tzh * 3600 + tzm * 60);
            break;
        }
    }
    return utc;
}

bool extractDouble(const mini_json::JsonValue &obj, const std::string &path,
                   double &out) {
    if (path.empty()) return false;
    const auto *v = obj.atPath(path);
    if (!v || v->isNull()) return false;
    if (v->isNumber()) {
        out = v->asDouble();
        return std::isfinite(out);
    }
    if (v->isString()) {
        const auto &s = v->asString();
        if (s.empty()) return false;
        try {
            size_t idx = 0;
            out = std::stod(s, &idx);
            return idx > 0 && std::isfinite(out);
        } catch (...) {
            return false;
        }
    }
    return false;
}

std::string sanitizeCacheName(const std::string &id) {
    std::string out = id;
    for (char &c : out) {
        if (!std::isalnum(static_cast<unsigned char>(c)) && c != '_' &&
            c != '-') {
            c = '_';
        }
    }
    return out;
}

class ConfiguredAdapterBase : public IStationProvider {
  public:
    explicit ConfiguredAdapterBase(ConfiguredProviderSpec spec)
        : spec_(std::move(spec)) {}

    std::string name() const override { return spec_.name; }
    GeoBounds bounds() const override { return spec_.bounds; }
    bool isGlobal() const override {
        return spec_.providerTier == ProviderTier::StartupBackbone;
    }
    VarMask supportedVars() const override { return spec_.vars; }
    ProviderTier providerTier() const override { return spec_.providerTier; }
    QualityTier qualityTier() const override { return spec_.qualityTier; }
    double maxViewportSpanDeg() const override {
        return spec_.maxViewportSpanDeg;
    }

  protected:
    ConfiguredProviderSpec spec_;
};

class GenericJsonOrOgcAdapter final : public ConfiguredAdapterBase {
  public:
    using ConfiguredAdapterBase::ConfiguredAdapterBase;

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        const std::string cachePath =
            (fs::path(cacheDir) / "providers" /
             (sanitizeCacheName(spec_.id) + ".json"))
                .string();
        std::string body;
        if (!http_utils::httpGetCached(spec_.url, cachePath, kRegionalTtlSec,
                                       body, 20L)) {
            return false;
        }

        mini_json::JsonValue root;
        if (!mini_json::parseJson(body, root)) return false;

        const mini_json::JsonValue *itemsNode =
            spec_.itemsPath.empty() ? &root : root.atPath(spec_.itemsPath);
        if (!itemsNode || !itemsNode->isArray()) return false;

        const int64_t nowUtc = static_cast<int64_t>(std::time(nullptr));
        std::unordered_map<std::string, size_t> ogcIdx;
        for (const auto &item : *itemsNode->asArray()) {
            if (!spec_.indoorField.empty()) {
                double indoor = 0.0;
                if (extractDouble(item, spec_.indoorField, indoor) &&
                    indoor > 0.5) {
                    continue;
                }
            }

            double lat = 0.0, lon = 0.0;
            if (!extractDouble(item, spec_.latField, lat) ||
                !extractDouble(item, spec_.lonField, lon)) {
                continue;
            }

            StationObs obs;
            if (const auto *idNode = item.atPath(spec_.idField)) {
                if (idNode->isString())
                    obs.stationId = idNode->asString();
                else if (idNode->isNumber())
                    obs.stationId =
                        std::to_string(static_cast<int64_t>(idNode->asDouble()));
            }
            if (obs.stationId.empty()) continue;

            obs.latDeg = lat;
            obs.lonDeg = lon;
            if (extractDouble(item, spec_.elevField, obs.elevationM)) {
                obs.hasElevation = true;
            }
            obs.qualityTier = spec_.qualityTier;
            obs.timestampSec = 0;
            if (!spec_.timeField.empty()) {
                if (const auto *tNode = item.atPath(spec_.timeField)) {
                    if (tNode->isString()) {
                        obs.timestampSec = parseIso8601Utc(tNode->asString());
                    } else if (tNode->isNumber()) {
                        obs.timestampSec = tNode->asInt64(0);
                    }
                }
            } else {
                obs.timestampSec = nowUtc;
            }
            if (obs.timestampSec <= 0) continue;

            double v = 0.0;
            if (extractDouble(item, spec_.tempField, v)) {
                const double c =
                    (spec_.tempUnit == "f") ? ((v - 32.0) * 5.0 / 9.0) : v;
                if (c >= -90.0 && c <= 65.0) {
                    obs.tempC = c;
                    obs.tempTimestampSec = obs.timestampSec;
                }
            }
            if (extractDouble(item, spec_.windField, v)) {
                double ms = v;
                if (spec_.windUnit == "kt") ms = v * 0.514444;
                else if (spec_.windUnit == "kmh") ms = v / 3.6;
                else if (spec_.windUnit == "mph") ms = v * 0.44704;
                if (ms >= 0.0 && ms <= 120.0) {
                    obs.windSpeedMs = ms;
                    obs.windTimestampSec = obs.timestampSec;
                }
            }
            if (extractDouble(item, spec_.solarField, v)) {
                double wm2 = 0.0;
                int64_t midTs = obs.timestampSec;
                if (normalizeSolarWm2(v, spec_.solarUnit, spec_.solarIntervalSec,
                                      obs.timestampSec, wm2, midTs)) {
                    obs.solarWm2 = wm2;
                    obs.solarTimestampSec = midTs;
                }
            }

            // Support OGC Features long-format (e.g. DMI parameterId + value)
            if (const auto *pidNode = item.atPath("properties.parameterId")) {
                const std::string &pid = pidNode->asString();
                double pv = 0.0;
                if (extractDouble(item, "properties.value", pv)) {
                    if (pid == "temp_dry") {
                        obs.tempC = pv;
                        obs.tempTimestampSec = obs.timestampSec;
                    } else if (pid == "wind_speed") {
                        obs.windSpeedMs = pv;
                        obs.windTimestampSec = obs.timestampSec;
                    } else if (pid == "radia_glob") {
                        double wm2 = 0.0;
                        int64_t midTs = obs.timestampSec;
                        if (normalizeSolarWm2(pv, spec_.solarUnit,
                                              spec_.solarIntervalSec,
                                              obs.timestampSec, wm2, midTs)) {
                            obs.solarWm2 = wm2;
                            obs.solarTimestampSec = midTs;
                        }
                    }
                }
            }

            if (obs.tempC.has_value() || obs.solarWm2.has_value() ||
                obs.windSpeedMs.has_value()) {
                const auto it = ogcIdx.find(obs.stationId);
                if (it != ogcIdx.end()) {
                    auto &dst = out[it->second];
                    if (obs.tempC.has_value() &&
                        obs.tempTimestampSec >= dst.tempTimestampSec) {
                        dst.tempC = obs.tempC;
                        dst.tempTimestampSec = obs.tempTimestampSec;
                    }
                    if (obs.solarWm2.has_value() &&
                        obs.solarTimestampSec >= dst.solarTimestampSec) {
                        dst.solarWm2 = obs.solarWm2;
                        dst.solarTimestampSec = obs.solarTimestampSec;
                    }
                    if (obs.windSpeedMs.has_value() &&
                        obs.windTimestampSec >= dst.windTimestampSec) {
                        dst.windSpeedMs = obs.windSpeedMs;
                        dst.windTimestampSec = obs.windTimestampSec;
                    }
                    if (obs.timestampSec > dst.timestampSec)
                        dst.timestampSec = obs.timestampSec;
                } else {
                    ogcIdx[obs.stationId] = out.size();
                    out.push_back(std::move(obs));
                }
            }
        }
        return !out.empty();
    }
};

class GenericCsvOrErddapAdapter final : public ConfiguredAdapterBase {
  public:
    using ConfiguredAdapterBase::ConfiguredAdapterBase;

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        const std::string cachePath =
            (fs::path(cacheDir) / "providers" /
             (sanitizeCacheName(spec_.id) + ".csv"))
                .string();
        std::string body;
        if (!http_utils::httpGetCached(spec_.url, cachePath, kRegionalTtlSec,
                                       body, 20L)) {
            return false;
        }

        std::istringstream iss(body);
        std::string headerLine;
        if (!std::getline(iss, headerLine)) return false;

        auto splitRow = [&](const std::string &line) {
            std::vector<std::string> cols;
            std::string cur;
            bool inQuotes = false;
            for (size_t i = 0; i < line.size(); ++i) {
                const char c = line[i];
                if (inQuotes) {
                    if (c == '"') {
                        if (i + 1 < line.size() && line[i + 1] == '"') {
                            cur.push_back('"');
                            ++i;
                        } else {
                            inQuotes = false;
                        }
                    } else {
                        cur.push_back(c);
                    }
                } else {
                    if (c == '"') {
                        inQuotes = true;
                    } else if (c == spec_.csvDelimiter) {
                        cols.push_back(cur);
                        cur.clear();
                    } else if (c != '\r') {
                        cur.push_back(c);
                    }
                }
            }
            cols.push_back(cur);
            return cols;
        };

        const auto headers = splitRow(headerLine);
        auto colIdx = [&](const std::string &name) -> int {
            if (name.empty()) return -1;
            for (size_t i = 0; i < headers.size(); ++i) {
                if (headers[i] == name) return static_cast<int>(i);
            }
            return -1;
        };

        const int iId = colIdx(spec_.idField);
        const int iLat = colIdx(spec_.latField);
        const int iLon = colIdx(spec_.lonField);
        const int iElev = colIdx(spec_.elevField);
        const int iTemp = colIdx(spec_.tempField);
        const int iSolar = colIdx(spec_.solarField);
        const int iWind = colIdx(spec_.windField);
        const int iTime = colIdx(spec_.timeField);
        if (iId < 0 || iLat < 0 || iLon < 0) return false;

        const int64_t nowUtc = static_cast<int64_t>(std::time(nullptr));
        std::string line;
        while (std::getline(iss, line)) {
            if (line.empty()) continue;
            const auto cols = splitRow(line);
            const auto getD = [&](int idx, double &val) -> bool {
                if (idx < 0 || static_cast<size_t>(idx) >= cols.size())
                    return false;
                if (cols[idx].empty() || cols[idx] == "NaN") return false;
                try {
                    size_t n = 0;
                    val = std::stod(cols[idx], &n);
                    return n > 0 && std::isfinite(val);
                } catch (...) {
                    return false;
                }
            };

            double lat = 0.0, lon = 0.0;
            if (!getD(iLat, lat) || !getD(iLon, lon)) continue;

            StationObs obs;
            obs.stationId = cols[static_cast<size_t>(iId)];
            if (obs.stationId.empty()) continue;
            obs.latDeg = lat;
            obs.lonDeg = lon;
            if (getD(iElev, obs.elevationM)) {
                obs.hasElevation = true;
            }
            obs.qualityTier = spec_.qualityTier;
            obs.timestampSec = 0;
            if (iTime >= 0 && static_cast<size_t>(iTime) < cols.size()) {
                obs.timestampSec = parseIso8601Utc(cols[static_cast<size_t>(iTime)]);
            } else if (iTime < 0) {
                obs.timestampSec = nowUtc;
            }
            if (obs.timestampSec <= 0) continue;

            double v = 0.0;
            if (getD(iTemp, v)) {
                const double c =
                    (spec_.tempUnit == "f") ? ((v - 32.0) * 5.0 / 9.0) : v;
                if (c >= -90.0 && c <= 65.0) obs.tempC = c;
            }
            if (getD(iWind, v)) {
                if (spec_.windUnit == "kt") obs.windSpeedMs = v * 0.514444;
                else if (spec_.windUnit == "kmh") obs.windSpeedMs = v / 3.6;
                else if (spec_.windUnit == "mph") obs.windSpeedMs = v * 0.44704;
                else obs.windSpeedMs = v;
            }
            if (getD(iSolar, v)) {
                double wm2 = 0.0;
                int64_t midTs = obs.timestampSec;
                if (normalizeSolarWm2(v, spec_.solarUnit, spec_.solarIntervalSec,
                                      obs.timestampSec, wm2, midTs)) {
                    obs.solarWm2 = wm2;
                    obs.solarTimestampSec = midTs;
                }
            }

            if (obs.tempC.has_value() || obs.solarWm2.has_value() ||
                obs.windSpeedMs.has_value()) {
                out.push_back(std::move(obs));
            }
        }
        return !out.empty();
    }
};

VarMask parseVarMask(const mini_json::JsonValue *arr) {
    VarMask m = VarMask::None;
    if (!arr || !arr->isArray()) return VarMask::Temp;
    for (const auto &v : *arr->asArray()) {
        const auto &s = v.asString();
        if (s == "temp") m = m | VarMask::Temp;
        else if (s == "solar") m = m | VarMask::SolarGhi;
        else if (s == "wind") m = m | VarMask::Wind;
        else if (s == "humidity") m = m | VarMask::Humidity;
        else if (s == "pressure") m = m | VarMask::Pressure;
        else if (s == "precip") m = m | VarMask::Precip;
        else if (s == "snow") m = m | VarMask::Snow;
    }
    return m;
}

ProviderTier parseProviderTier(const std::string &s) {
    if (s == "startup_backbone") return ProviderTier::StartupBackbone;
    if (s == "dense_zoom_gated") return ProviderTier::DenseZoomGated;
    return ProviderTier::RegionalLazy;
}

QualityTier parseQualityTier(const std::string &s) {
    if (s == "reference_pyranometer") return QualityTier::ReferencePyranometer;
    if (s == "official_aviation") return QualityTier::OfficialAviation;
    if (s == "citizen_iot") return QualityTier::CitizenIoT;
    return QualityTier::OfficialNMHS;
}

SolarUnit parseSolarUnit(const std::string &s) {
    if (s == "kwh_m2") return SolarUnit::KwhM2;
    if (s == "kj_m2") return SolarUnit::KjM2;
    if (s == "mj_m2") return SolarUnit::MjM2;
    return SolarUnit::Wm2;
}

} // namespace

std::shared_ptr<IStationProvider> makeConfiguredProvider(
    const ConfiguredProviderSpec &spec) {
    if (spec.adapter == "generic_csv" || spec.adapter == "erddap_table") {
        return std::make_shared<GenericCsvOrErddapAdapter>(spec);
    }
    return std::make_shared<GenericJsonOrOgcAdapter>(spec);
}

size_t loadConfiguredProviders(const std::string &jsonPath,
                               StationProviderPool &pool) {
    std::string raw;
    if (!http_utils::readFileString(jsonPath, raw)) return 0;

    mini_json::JsonValue root;
    if (!mini_json::parseJson(raw, root)) return 0;

    const auto *arr = root.field("providers");
    if (!arr || !arr->isArray()) return 0;

    size_t added = 0;
    for (const auto &entry : *arr->asArray()) {
        if (const auto *en = entry.field("enabled");
            en && en->isBool() && !en->asBool(true)) {
            continue;
        }
        ConfiguredProviderSpec spec;
        if (const auto *v = entry.field("id")) spec.id = v->asString();
        if (const auto *v = entry.field("name")) spec.name = v->asString();
        if (const auto *v = entry.field("adapter")) spec.adapter = v->asString();
        if (const auto *v = entry.field("url")) spec.url = v->asString();
        if (spec.id.empty() || spec.url.empty()) continue;

        if (const auto *b = entry.field("bounds")) {
            if (const auto *v = b->field("min_lat")) spec.bounds.minLat = v->asDouble(-90.0);
            if (const auto *v = b->field("max_lat")) spec.bounds.maxLat = v->asDouble(90.0);
            if (const auto *v = b->field("min_lon")) spec.bounds.minLon = v->asDouble(-180.0);
            if (const auto *v = b->field("max_lon")) spec.bounds.maxLon = v->asDouble(180.0);
        }

        spec.vars = parseVarMask(entry.field("vars"));
        if (const auto *v = entry.field("provider_tier"))
            spec.providerTier = parseProviderTier(v->asString());
        if (const auto *v = entry.field("quality_tier"))
            spec.qualityTier = parseQualityTier(v->asString());
        if (const auto *v = entry.field("max_viewport_span_deg"))
            spec.maxViewportSpanDeg = v->asDouble(180.0);
        if (const auto *v = entry.field("solar_unit"))
            spec.solarUnit = parseSolarUnit(v->asString());
        if (const auto *v = entry.field("solar_interval_sec"))
            spec.solarIntervalSec = static_cast<int>(v->asInt64(3600));
        if (const auto *v = entry.field("temp_unit"))
            spec.tempUnit = v->asString();
        if (const auto *v = entry.field("wind_unit"))
            spec.windUnit = v->asString();

        if (const auto *f = entry.field("fields")) {
            if (const auto *v = f->field("items")) spec.itemsPath = v->asString();
            if (const auto *v = f->field("id")) spec.idField = v->asString();
            if (const auto *v = f->field("lat")) spec.latField = v->asString();
            if (const auto *v = f->field("lon")) spec.lonField = v->asString();
            if (const auto *v = f->field("elev")) spec.elevField = v->asString();
            if (const auto *v = f->field("temp")) spec.tempField = v->asString();
            if (const auto *v = f->field("solar")) spec.solarField = v->asString();
            if (const auto *v = f->field("wind")) spec.windField = v->asString();
            if (const auto *v = f->field("time")) spec.timeField = v->asString();
            if (const auto *v = f->field("indoor")) spec.indoorField = v->asString();
        }

        pool.addProvider(makeConfiguredProvider(spec));
        ++added;
    }
    return added;
}

// ============================================================================
// Sensor.Community Bbox Provider (Fast, Zero-Auth, Outdoor Citizen IoT)
// ============================================================================
class SensorCommunityBboxProvider final : public IStationProvider {
  public:
    std::string name() const override { return "Sensor.Community"; }
    GeoBounds bounds() const override { return {-90.0, 90.0, -180.0, 180.0}; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::Humidity | VarMask::Pressure;
    }
    ProviderTier providerTier() const override {
        return ProviderTier::DenseZoomGated;
    }
    QualityTier qualityTier() const override { return QualityTier::CitizenIoT; }
    FetchMode fetchMode() const override { return FetchMode::StationCatalog; }
    double maxViewportSpanDeg() const override { return 18.0; }

    bool fetchLatest(const std::string &, std::vector<StationObs> &) override {
        return false; // Viewport-only
    }

    bool fetchViewport(const GeoBounds &vp, const std::string &cacheDir,
                       std::vector<StationObs> &out) override {
        out.clear();
        const double minLat = std::max(-85.0, std::floor(vp.minLat / 2.0) * 2.0);
        const double maxLat = std::min(85.0, std::ceil(vp.maxLat / 2.0) * 2.0);
        const double minLon = std::max(-180.0, std::floor(vp.minLon / 2.0) * 2.0);
        const double maxLon = std::min(180.0, std::ceil(vp.maxLon / 2.0) * 2.0);

        char urlBuf[256];
        std::snprintf(urlBuf, sizeof(urlBuf),
                      "https://data.sensor.community/airrohr/v1/filter/"
                      "box=%.2f,%.2f,%.2f,%.2f",
                      minLat, minLon, maxLat, maxLon);
        char cacheKey[128];
        std::snprintf(cacheKey, sizeof(cacheKey),
                      "sc_%.0f_%.0f_%.0f_%.0f.json", minLat, maxLat, minLon,
                      maxLon);
        const std::string cachePath =
            (fs::path(cacheDir) / "providers" / cacheKey).string();

        std::string body;
        if (!http_utils::httpGetCached(urlBuf, cachePath, 600, body, 15L)) {
            return false;
        }

        mini_json::JsonValue root;
        if (!mini_json::parseJson(body, root) || !root.isArray()) return false;

        const int64_t nowUtc = static_cast<int64_t>(std::time(nullptr));
        for (const auto &item : *root.asArray()) {
            double indoor = 0.0;
            if (extractDouble(item, "location.indoor", indoor) && indoor > 0.5) {
                continue;
            }
            double lat = 0.0, lon = 0.0;
            if (!extractDouble(item, "location.latitude", lat) ||
                !extractDouble(item, "location.longitude", lon)) {
                continue;
            }
            const auto *idNode = item.atPath("location.id");
            if (!idNode) continue;
            std::string sid =
                idNode->isString()
                    ? ("SC_" + idNode->asString())
                    : ("SC_" + std::to_string(idNode->asInt64(0)));

            StationObs obs;
            obs.stationId = std::move(sid);
            obs.latDeg = lat;
            obs.lonDeg = lon;
            if (extractDouble(item, "location.altitude", obs.elevationM)) {
                obs.hasElevation = true;
            }
            obs.qualityTier = QualityTier::CitizenIoT;
            obs.timestampSec = nowUtc;
            if (const auto *tsNode = item.field("timestamp");
                tsNode && tsNode->isString()) {
                std::string tsStr = tsNode->asString();
                if (tsStr.size() >= 19 && tsStr[10] == ' ') tsStr[10] = 'T';
                const int64_t parsed = parseIso8601Utc(tsStr);
                if (parsed > 0) obs.timestampSec = parsed;
            }

            if (const auto *svs = item.field("sensordatavalues");
                svs && svs->isArray()) {
                for (const auto &sv : *svs->asArray()) {
                    const auto *vt = sv.field("value_type");
                    if (!vt) continue;
                    const std::string &type = vt->asString();
                    double val = 0.0;
                    if (!extractDouble(sv, "value", val)) continue;
                    if (type == "temperature" && val >= -45.0 && val <= 55.0) {
                        obs.tempC = val;
                    } else if (type == "humidity" && val >= 0.0 &&
                               val <= 100.0) {
                        obs.humidityPct = val;
                    } else if (type == "pressure" && val >= 50000.0 &&
                               val <= 110000.0) {
                        obs.pressureHpa = val / 100.0;
                        obs.pressureRef = 2; // PressureRef::Station
                    }
                }
            }

            if (obs.tempC.has_value() || obs.humidityPct.has_value() ||
                obs.pressureHpa.has_value()) {
                out.push_back(std::move(obs));
            }
        }
        return !out.empty();
    }
};

// ============================================================================
// SMHI Sweden Open Data (Temp + Solar GHI)
// ============================================================================
class SmhiProvider final : public IStationProvider {
  public:
    std::string name() const override { return "SMHI"; }
    GeoBounds bounds() const override { return {55.0, 69.5, 10.5, 24.5}; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::SolarGhi;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        std::unordered_map<std::string, size_t> idxMap;
        auto fetchParam = [&](int paramId, bool isSolar) {
            const std::string url =
                "https://opendata-download-metobs.smhi.se/api/version/1.0/"
                "parameter/" +
                std::to_string(paramId) +
                "/station-set/all/period/latest-hour/data.json";
            const std::string cachePath =
                (fs::path(cacheDir) / "providers" /
                 ("smhi_p" + std::to_string(paramId) + ".json"))
                    .string();
            std::string body;
            if (!http_utils::httpGetCached(url, cachePath, kRegionalTtlSec,
                                           body, 15L)) {
                return;
            }
            mini_json::JsonValue root;
            if (!mini_json::parseJson(body, root)) return;
            const auto *stns = root.field("station");
            if (!stns || !stns->isArray()) return;
            for (const auto &st : *stns->asArray()) {
                const auto *keyNode = st.field("key");
                if (!keyNode) continue;
                const std::string sid = "SMHI_" + keyNode->asString();
                double lat = 0.0, lon = 0.0;
                if (!extractDouble(st, "latitude", lat) ||
                    !extractDouble(st, "longitude", lon)) {
                    continue;
                }
                const auto *vals = st.field("value");
                if (!vals || !vals->isArray() || vals->asArray()->empty())
                    continue;
                const auto &latest = vals->asArray()->back();
                double val = 0.0;
                if (!extractDouble(latest, "value", val)) continue;

                size_t idx = 0;
                if (const auto it = idxMap.find(sid); it != idxMap.end()) {
                    idx = it->second;
                } else {
                    idx = out.size();
                    idxMap[sid] = idx;
                    StationObs obs;
                    obs.stationId = sid;
                    obs.latDeg = lat;
                    obs.lonDeg = lon;
                    if (extractDouble(st, "height", obs.elevationM)) {
                        obs.hasElevation = true;
                    }
                    obs.timestampSec = static_cast<int64_t>(std::time(nullptr));
                    if (const auto *dNode = latest.field("date");
                        dNode && dNode->isNumber()) {
                        const int64_t ms = dNode->asInt64(0);
                        if (ms > 1000000000000LL) obs.timestampSec = ms / 1000;
                        else if (ms > 1000000000LL) obs.timestampSec = ms;
                    }
                    out.push_back(std::move(obs));
                }
                if (isSolar) {
                    if (val >= 0.0 && val <= 1600.0) out[idx].solarWm2 = val;
                } else {
                    if (val >= -50.0 && val <= 50.0) out[idx].tempC = val;
                }
            }
        };

        fetchParam(1, false);
        fetchParam(11, true);
        return !out.empty();
    }
};

// ============================================================================
// IPMA Portugal Open Data (Temp + Wind + Solar GHI)
// ============================================================================
class IpmaProvider final : public IStationProvider {
  public:
    std::string name() const override { return "IPMA"; }
    GeoBounds bounds() const override { return {32.0, 42.5, -32.0, -6.0}; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::SolarGhi | VarMask::Wind |
               VarMask::Humidity | VarMask::Pressure | VarMask::Precip;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        std::string stnsBody, obsBody;
        if (!http_utils::httpGetCached(
                "https://api.ipma.pt/open-data/observation/meteorology/"
                "stations/stations.json",
                (fs::path(cacheDir) / "providers" / "ipma_stns.json").string(),
                24 * 3600, stnsBody, 15L) ||
            !http_utils::httpGetCached(
                "https://api.ipma.pt/open-data/observation/meteorology/"
                "stations/observations.json",
                (fs::path(cacheDir) / "providers" / "ipma_obs.json").string(),
                kRegionalTtlSec, obsBody, 15L)) {
            return false;
        }

        mini_json::JsonValue stnsRoot, obsRoot;
        if (!mini_json::parseJson(stnsBody, stnsRoot) ||
            !mini_json::parseJson(obsBody, obsRoot) || !stnsRoot.isArray() ||
            !obsRoot.isObject()) {
            return false;
        }

        struct Coord {
            double lat;
            double lon;
        };
        std::unordered_map<std::string, Coord> coords;
        for (const auto &f : *stnsRoot.asArray()) {
            double lat = 0.0, lon = 0.0;
            if (!extractDouble(f, "geometry.coordinates.1", lat) ||
                !extractDouble(f, "geometry.coordinates.0", lon)) {
                continue;
            }
            if (const auto *idN = f.atPath("properties.idEstacao")) {
                coords[std::to_string(idN->asInt64(0))] = {lat, lon};
            }
        }

        // observations.json: { "2026-12-26T21:00": { "1210881": { "temperatura": ... } } }
        std::string latestKey;
        for (const auto &kv : *obsRoot.asObject()) {
            if (kv.first > latestKey) latestKey = kv.first;
        }
        if (latestKey.empty()) return false;
        const auto *latestMap = obsRoot.field(latestKey);
        if (!latestMap || !latestMap->isObject()) return false;

        const int64_t ts = parseIso8601Utc(latestKey + ":00");
        for (const auto &kv : *latestMap->asObject()) {
            const auto cit = coords.find(kv.first);
            if (cit == coords.end()) continue;
            StationObs obs;
            obs.stationId = "IPMA_" + kv.first;
            obs.latDeg = cit->second.lat;
            obs.lonDeg = cit->second.lon;
            obs.timestampSec = ts > 0 ? ts : static_cast<int64_t>(std::time(nullptr));

            double v = 0.0;
            if (extractDouble(kv.second, "temperatura", v) && v > -90.0)
                obs.tempC = v;
            if (extractDouble(kv.second, "intensidadeVento", v) && v >= 0.0)
                obs.windSpeedMs = v;
            if (extractDouble(kv.second, "radiacao", v) && v >= 0.0) {
                double wm2 = 0.0;
                int64_t midTs = obs.timestampSec;
                if (normalizeSolarWm2(v, SolarUnit::KjM2, 3600,
                                      obs.timestampSec, wm2, midTs)) {
                    obs.solarWm2 = wm2;
                    obs.solarTimestampSec = midTs;
                }
            }
            if (extractDouble(kv.second, "humidade", v) && v >= 0.0 &&
                v <= 100.0)
                obs.humidityPct = v;
            if (extractDouble(kv.second, "pressao", v) && v >= 850.0 &&
                v <= 1100.0) {
                obs.pressureHpa = v;
                obs.pressureRef = 1; // PressureRef::Mslp
            }
            if (extractDouble(kv.second, "precAcumulada", v) && v >= 0.0 &&
                v <= 500.0)
                obs.precipMmH = v;
            if (obs.tempC.has_value() || obs.solarWm2.has_value() ||
                obs.windSpeedMs.has_value() || obs.humidityPct.has_value() ||
                obs.pressureHpa.has_value() || obs.precipMmH.has_value()) {
                out.push_back(std::move(obs));
            }
        }
        return !out.empty();
    }
};

std::shared_ptr<IStationProvider> makeSensorCommunityProvider() {
    return std::make_shared<SensorCommunityBboxProvider>();
}

std::shared_ptr<IStationProvider> makeSmhiProvider() {
    return std::make_shared<SmhiProvider>();
}

std::shared_ptr<IStationProvider> makeIpmaProvider() {
    return std::make_shared<IpmaProvider>();
}
