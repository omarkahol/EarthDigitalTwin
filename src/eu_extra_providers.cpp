#include "eu_extra_providers.hpp"

#include "http_utils.hpp"
#include "mini_json.hpp"

#include <zlib.h>

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <limits>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <unordered_map>
#include <vector>

namespace fs = std::filesystem;

namespace {

constexpr int kLiveTtlSeconds = 15 * 60;       // 15 minutes
constexpr int kMetadataTtlSeconds = 24 * 3600; // 24 hours
constexpr double kKnotsToMs = 0.514444;
constexpr double kPi = 3.14159265358979323846;
constexpr double kWebMercatorOrigin = 20037508.342789244;

std::string trim(const std::string &s) {
    size_t b = 0;
    while (b < s.size() &&
           std::isspace(static_cast<unsigned char>(s[b]))) {
        ++b;
    }
    size_t e = s.size();
    while (e > b &&
           std::isspace(static_cast<unsigned char>(s[e - 1]))) {
        --e;
    }
    return s.substr(b, e - b);
}

bool parseDoubleStrict(const std::string &raw, double &out,
                       bool allowCommaDecimal = false) {
    std::string s = trim(raw);
    if (s.empty() || s == "-" || s == "--" || s == "null" || s == "NaN" ||
        s == "nan" || s == "indisponibil") {
        return false;
    }
    if (allowCommaDecimal) {
        std::replace(s.begin(), s.end(), ',', '.');
    }
    char *endPtr = nullptr;
    const double v = std::strtod(s.c_str(), &endPtr);
    if (endPtr == s.c_str() || !std::isfinite(v)) return false;
    out = v;
    return true;
}

bool parseJsonDouble(const mini_json::JsonValue *v, double &out,
                     bool allowCommaDecimal = false) {
    if (!v || v->isNull()) return false;
    if (v->isNumber()) {
        const double d = v->asDouble(std::numeric_limits<double>::quiet_NaN());
        if (!std::isfinite(d)) return false;
        out = d;
        return true;
    }
    if (v->isString()) {
        return parseDoubleStrict(v->asString(), out, allowCommaDecimal);
    }
    return false;
}

bool validLatLon(double lat, double lon) {
    return std::isfinite(lat) && std::isfinite(lon) && lat >= -90.0 &&
           lat <= 90.0 && lon >= -180.0 && lon <= 180.0 &&
           !(std::abs(lat) < 1e-6 && std::abs(lon) < 1e-6);
}

int64_t nowUtcSec() { return static_cast<int64_t>(std::time(nullptr)); }

std::string formatUtcIso(int64_t epochSec) {
    std::time_t tt = static_cast<std::time_t>(epochSec);
    std::tm tmUtc{};
    gmtime_r(&tt, &tmUtc);
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%04d-%02d-%02dT%02d:%02d:%02dZ",
                  tmUtc.tm_year + 1900, tmUtc.tm_mon + 1, tmUtc.tm_mday,
                  tmUtc.tm_hour, tmUtc.tm_min, tmUtc.tm_sec);
    return std::string(buf);
}

std::string formatUtcIsoNoZ(int64_t epochSec) {
    std::time_t tt = static_cast<std::time_t>(epochSec);
    std::tm tmUtc{};
    gmtime_r(&tt, &tmUtc);
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%04d-%02d-%02dT%02d:%02d:%02d",
                  tmUtc.tm_year + 1900, tmUtc.tm_mon + 1, tmUtc.tm_mday,
                  tmUtc.tm_hour, tmUtc.tm_min, tmUtc.tm_sec);
    return std::string(buf);
}

// Parses ISO-8601 timestamps like "2026-12-26T21:30:00Z",
// "2026-12-26T21:30:00+01:00", "2026-12-26 21:20:00", "202612262120".
int64_t parseTimestampUtc(const std::string &raw, int defaultTzOffsetSec = 0) {
    std::string s = trim(raw);
    if (s.empty()) return nowUtcSec();

    int Y = 0, M = 0, D = 0, h = 0, m = 0, sec = 0;
    int tzOffsetSec = defaultTzOffsetSec;

    if (s.size() == 12 &&
        std::all_of(s.begin(), s.end(),
                    [](unsigned char c) { return std::isdigit(c); })) {
        Y = std::stoi(s.substr(0, 4));
        M = std::stoi(s.substr(4, 2));
        D = std::stoi(s.substr(6, 2));
        h = std::stoi(s.substr(8, 2));
        m = std::stoi(s.substr(10, 2));
        sec = 0;
        tzOffsetSec = 0;
    } else if (std::sscanf(s.c_str(), "%d-%d-%d%*c%d:%d:%d", &Y, &M, &D, &h,
                           &m, &sec) >= 5) {
        // Check for trailing timezone offset (+HH:MM, +HH, -HH:MM, Z)
        const size_t tPos = s.find('T');
        if (tPos != std::string::npos) {
            const size_t zPos = s.find('Z', tPos);
            if (zPos != std::string::npos) {
                tzOffsetSec = 0;
            } else {
                const size_t plusPos = s.find('+', tPos);
                const size_t minusPos = s.find('-', tPos);
                const size_t signPos = (plusPos != std::string::npos)
                                           ? plusPos
                                           : minusPos;
                if (signPos != std::string::npos) {
                    const int sign = (s[signPos] == '-') ? -1 : 1;
                    int tzh = 0, tzm = 0;
                    if (std::sscanf(s.c_str() + signPos + 1, "%d:%d", &tzh,
                                    &tzm) >= 1) {
                        tzOffsetSec = sign * (tzh * 3600 + tzm * 60);
                    }
                }
            }
        }
    } else {
        return nowUtcSec();
    }

    std::tm tmVal{};
    tmVal.tm_year = Y - 1900;
    tmVal.tm_mon = M - 1;
    tmVal.tm_mday = D;
    tmVal.tm_hour = h;
    tmVal.tm_min = m;
    tmVal.tm_sec = sec;
    const int64_t t = static_cast<int64_t>(timegm(&tmVal));
    if (t <= 0) return nowUtcSec();
    return t - tzOffsetSec;
}

// Returns EU Central European offset (+3600 CET / +7200 CEST) for local wall time.
int euCetOffsetSec(int yyyy, int mm, int dd, int hh) {
    auto dow = [](int y, int m, int d) {
        static constexpr int t_[] = {0, 3, 2, 5, 0, 3, 5, 1, 4, 6, 2, 4};
        if (m < 3) y -= 1;
        return (y + y / 4 - y / 100 + y / 400 + t_[m - 1] + d) % 7;
    };
    bool isCest = false;
    if (mm > 3 && mm < 10) {
        isCest = true;
    } else if (mm == 3) {
        const int lastSun = 31 - dow(yyyy, 3, 31);
        isCest = (dd > lastSun) || (dd == lastSun && hh >= 2);
    } else if (mm == 10) {
        const int lastSun = 31 - dow(yyyy, 10, 31);
        isCest = (dd < lastSun) || (dd == lastSun && hh < 3);
    }
    return isCest ? 7200 : 3600;
}

int64_t parseLocalEuTimestamp(const std::string &raw) {
    int Y = 0, M = 0, D = 0, h = 0, m = 0, sec = 0;
    if (std::sscanf(raw.c_str(), "%d-%d-%d%*1[T ]%d:%d:%d", &Y, &M, &D, &h,
                    &m, &sec) < 5) {
        return nowUtcSec();
    }
    std::tm tmVal{};
    tmVal.tm_year = Y - 1900;
    tmVal.tm_mon = M - 1;
    tmVal.tm_mday = D;
    tmVal.tm_hour = h;
    tmVal.tm_min = m;
    tmVal.tm_sec = sec;
    const int64_t t = static_cast<int64_t>(timegm(&tmVal));
    if (t <= 0) return nowUtcSec();
    return t - euCetOffsetSec(Y, M, D, h);
}

std::optional<double> compassToDegrees(const std::string &raw) {
    std::string s = trim(raw);
    for (char &c : s) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    static const std::unordered_map<std::string, double> kMap = {
        {"N", 0.0},     {"NNE", 22.5},  {"NE", 45.0},   {"ENE", 67.5},
        {"E", 90.0},    {"ESE", 112.5}, {"SE", 135.0},  {"SSE", 157.5},
        {"S", 180.0},   {"SSW", 202.5}, {"SW", 225.0},  {"WSW", 247.5},
        {"W", 270.0},   {"WNW", 292.5}, {"NW", 315.0},  {"NNW", 337.5},
        // Romanian / Italian variants
        {"V", 270.0},   {"NV", 315.0},  {"SV", 225.0},  {"NNV", 337.5},
        {"VNV", 292.5}, {"SSV", 202.5}, {"VSV", 247.5}, {"O", 270.0},
        {"NO", 315.0},  {"SO", 225.0},
    };
    const auto it = kMap.find(s);
    if (it != kMap.end()) return it->second;
    return std::nullopt;
}

std::string cachePathFor(const std::string &cacheDir,
                         const std::string &filename) {
    return (fs::path(cacheDir) / "eu_extra" / filename).string();
}

// Inflates the first entry of an in-memory single-file ZIP archive using zlib.
bool extractFirstZipEntry(const std::string &zipBytes, std::string &outData) {
    outData.clear();
    if (zipBytes.size() < 30) return false;
    const auto *p = reinterpret_cast<const uint8_t *>(zipBytes.data());
    // Local file header signature: 0x04034b50 ("PK\x03\x04")
    if (p[0] != 0x50 || p[1] != 0x4B || p[2] != 0x03 || p[3] != 0x04) {
        return false;
    }
    auto rd16 = [p](size_t off) -> uint16_t {
        return static_cast<uint16_t>(p[off]) |
               (static_cast<uint16_t>(p[off + 1]) << 8);
    };
    auto rd32 = [p](size_t off) -> uint32_t {
        return static_cast<uint32_t>(p[off]) |
               (static_cast<uint32_t>(p[off + 1]) << 8) |
               (static_cast<uint32_t>(p[off + 2]) << 16) |
               (static_cast<uint32_t>(p[off + 3]) << 24);
    };

    const uint16_t method = rd16(8);
    const uint32_t compSizeHdr = rd32(18);
    const uint32_t uncompSizeHdr = rd32(22);
    const uint16_t nameLen = rd16(26);
    const uint16_t extraLen = rd16(28);
    const size_t dataOffset = 30u + nameLen + extraLen;
    if (dataOffset >= zipBytes.size()) return false;

    const size_t availComp = (compSizeHdr > 0 && dataOffset + compSizeHdr <= zipBytes.size())
                                 ? static_cast<size_t>(compSizeHdr)
                                 : (zipBytes.size() - dataOffset);

    if (method == 0) {
        outData.assign(zipBytes.data() + dataOffset, availComp);
        return !outData.empty();
    }
    if (method != 8) return false; // only Stored or Deflate

    z_stream zs{};
    zs.next_in = const_cast<Bytef *>(p + dataOffset);
    zs.avail_in = static_cast<uInt>(availComp);
    if (inflateInit2(&zs, -MAX_WBITS) != Z_OK) return false;

    if (uncompSizeHdr > 0 && uncompSizeHdr < 64u * 1024u * 1024u) {
        outData.reserve(uncompSizeHdr);
    }
    char chunk[16384];
    int ret = Z_OK;
    while (ret == Z_OK) {
        zs.next_out = reinterpret_cast<Bytef *>(chunk);
        zs.avail_out = static_cast<uInt>(sizeof(chunk));
        ret = inflate(&zs, Z_NO_FLUSH);
        const size_t produced = sizeof(chunk) - zs.avail_out;
        if (produced > 0) outData.append(chunk, produced);
        if (outData.size() > 64u * 1024u * 1024u) {
            inflateEnd(&zs);
            outData.clear();
            return false;
        }
    }
    inflateEnd(&zs);
    return (ret == Z_STREAM_END || !outData.empty());
}

// Extracts text between <tag> and </tag> starting from `pos`.
bool extractXmlTag(const std::string &xml, size_t startPos, size_t endPos,
                   const std::string &tag, std::string &outText) {
    const std::string openTag = "<" + tag + ">";
    const std::string closeTag = "</" + tag + ">";
    const size_t a = xml.find(openTag, startPos);
    if (a == std::string::npos || a >= endPos) return false;
    const size_t contentStart = a + openTag.size();
    const size_t b = xml.find(closeTag, contentStart);
    if (b == std::string::npos || b > endPos) return false;
    outText = xml.substr(contentStart, b - contentStart);
    return true;
}

// ============================================================================
// 1. Poland IMGW-PIB (~788 stations, Temp + Wind + Humidity + Precip)
// ============================================================================
class ImgwPolandProvider final : public IStationProvider {
  public:
    std::string name() const override { return "IMGW-PL"; }
    GeoBounds bounds() const override { return {48.8, 55.1, 14.0, 24.3}; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::Wind | VarMask::Humidity |
               VarMask::Precip;
    }
    ProviderTier providerTier() const override {
        return ProviderTier::RegionalLazy;
    }
    QualityTier qualityTier() const override {
        return QualityTier::OfficialNMHS;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        std::string body;
        if (!http_utils::httpGetCached(
                "https://danepubliczne.imgw.pl/api/data/meteo",
                cachePathFor(cacheDir, "imgw_meteo.json"), kLiveTtlSeconds,
                body, 20L)) {
            return false;
        }
        mini_json::JsonValue root;
        if (!mini_json::parseJson(body, root) || !root.isArray()) return false;

        const auto *arr = root.asArray();
        out.reserve(arr->size());
        for (const auto &item : *arr) {
            if (!item.isObject()) continue;
            const auto *idV = item.field("kod_stacji");
            if (!idV || !idV->isString() || idV->asString().empty()) continue;

            double lat = 0.0, lon = 0.0;
            if (!parseJsonDouble(item.field("lat"), lat) ||
                !parseJsonDouble(item.field("lon"), lon) ||
                !validLatLon(lat, lon)) {
                continue;
            }

            StationObs obs;
            obs.stationId = "IMGW:" + idV->asString();
            obs.latDeg = lat;
            obs.lonDeg = lon;
            obs.qualityTier = QualityTier::OfficialNMHS;

            double elev = 0.0;
            if (parseJsonDouble(item.field("wysokosc_npm"), elev)) {
                obs.elevationM = elev;
                obs.hasElevation = true;
            }

            double val = 0.0;
            int64_t ts = 0;
            if (parseJsonDouble(item.field("temperatura_powietrza"), val) &&
                val >= -60.0 && val <= 60.0) {
                obs.tempC = val;
                if (const auto *tv = item.field("temperatura_powietrza_data");
                    tv && tv->isString()) {
                    ts = parseTimestampUtc(tv->asString(), 0);
                }
            }
            if (parseJsonDouble(item.field("wiatr_srednia_predkosc"), val) &&
                val >= 0.0 && val <= 100.0) {
                obs.windSpeedMs = val;
                if (ts == 0) {
                    if (const auto *tv =
                            item.field("wiatr_srednia_predkosc_data");
                        tv && tv->isString()) {
                        ts = parseTimestampUtc(tv->asString(), 0);
                    }
                }
            }
            if (parseJsonDouble(item.field("wiatr_kierunek"), val) &&
                val >= 0.0 && val <= 360.0) {
                obs.windDirDeg = val;
            }
            if (parseJsonDouble(item.field("wilgotnosc_wzgledna"), val) &&
                val >= 0.0 && val <= 100.0) {
                obs.humidityPct = val;
            }
            if (parseJsonDouble(item.field("opad_10min"), val) &&
                val >= 0.0 && val <= 200.0) {
                obs.precipMmH = val * 6.0;
            }

            if (!obs.tempC.has_value() && !obs.windSpeedMs.has_value() &&
                !obs.humidityPct.has_value() && !obs.precipMmH.has_value()) {
                continue;
            }
            obs.timestampSec = (ts > 0) ? ts : nowUtcSec();
            out.push_back(std::move(obs));
        }
        return !out.empty();
    }
};

// ============================================================================
// 2. Hungary HungaroMet / OMSZ (~296 stations, Temp + Solar GHI + Wind)
// ============================================================================
class HungaroMetProvider final : public IStationProvider {
  public:
    std::string name() const override { return "HungaroMet"; }
    GeoBounds bounds() const override { return {45.6, 48.7, 16.0, 23.0}; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::SolarGhi | VarMask::Wind |
               VarMask::Humidity | VarMask::Pressure | VarMask::Precip;
    }
    ProviderTier providerTier() const override {
        return ProviderTier::RegionalLazy;
    }
    QualityTier qualityTier() const override {
        return QualityTier::OfficialNMHS;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        std::string zipBytes;
        if (!http_utils::httpGetCached(
                "https://odp.met.hu/weather/weather_reports/synoptic/hungary/"
                "10_minutes/csv/HABP_10M_SYNOP_LATEST.csv.zip",
                cachePathFor(cacheDir, "hungaromet_10m.zip"), kLiveTtlSeconds,
                zipBytes, 20L)) {
            return false;
        }
        std::string csv;
        if (!extractFirstZipEntry(zipBytes, csv) || csv.empty()) return false;

        std::istringstream iss(csv);
        std::string headerLine;
        if (!std::getline(iss, headerLine)) return false;

        std::unordered_map<std::string, size_t> col;
        {
            std::istringstream hs(headerLine);
            std::string tok;
            size_t idx = 0;
            while (std::getline(hs, tok, ';')) {
                col[trim(tok)] = idx++;
            }
        }
        auto getCol = [&](const std::string &k) -> int {
            const auto it = col.find(k);
            return (it != col.end()) ? static_cast<int>(it->second) : -1;
        };
        const int iTime = getCol("Time");
        const int iId = getCol("StationNumber");
        const int iLat = getCol("Latitude");
        const int iLon = getCol("Longitude");
        const int iElev = getCol("Elevation");
        const int iT = getCol("t");
        const int iSr = getCol("sr");
        const int iFs = getCol("fs");
        const int iFsd = getCol("fsd");
        const int iU = getCol("u");
        const int iP = getCol("p");
        const int iR = getCol("r");
        if (iId < 0 || iLat < 0 || iLon < 0) return false;

        std::string line;
        std::vector<std::string> fields;
        while (std::getline(iss, line)) {
            if (line.empty()) continue;
            fields.clear();
            std::istringstream ls(line);
            std::string tok;
            while (std::getline(ls, tok, ';')) {
                fields.push_back(trim(tok));
            }
            auto fieldVal = [&](int idx, double &v) -> bool {
                if (idx < 0 || static_cast<size_t>(idx) >= fields.size()) {
                    return false;
                }
                if (!parseDoubleStrict(fields[static_cast<size_t>(idx)], v)) {
                    return false;
                }
                return v > -900.0;
            };

            if (static_cast<size_t>(iId) >= fields.size() ||
                fields[static_cast<size_t>(iId)].empty()) {
                continue;
            }
            double lat = 0.0, lon = 0.0;
            if (!fieldVal(iLat, lat) || !fieldVal(iLon, lon) ||
                !validLatLon(lat, lon)) {
                continue;
            }

            StationObs obs;
            obs.stationId = "OMSZ:" + fields[static_cast<size_t>(iId)];
            obs.latDeg = lat;
            obs.lonDeg = lon;
            obs.qualityTier = QualityTier::OfficialNMHS;
            obs.timestampSec =
                (iTime >= 0 && static_cast<size_t>(iTime) < fields.size())
                    ? parseTimestampUtc(fields[static_cast<size_t>(iTime)], 0)
                    : nowUtcSec();

            double v = 0.0;
            if (fieldVal(iElev, v)) {
                obs.elevationM = v;
                obs.hasElevation = true;
            }
            if (fieldVal(iT, v) && v >= -60.0 && v <= 60.0) obs.tempC = v;
            if (fieldVal(iSr, v)) {
                double wm2 = 0.0;
                int64_t midTs = obs.timestampSec;
                if (normalizeSolarWm2(v, SolarUnit::Wm2, 600, obs.timestampSec,
                                      wm2, midTs)) {
                    obs.solarWm2 = wm2;
                    obs.solarTimestampSec = midTs;
                }
            }
            if (fieldVal(iFs, v) && v >= 0.0 && v <= 100.0) {
                obs.windSpeedMs = v;
            }
            if (fieldVal(iFsd, v) && v >= 0.0 && v <= 360.0) {
                obs.windDirDeg = v;
            }
            if (fieldVal(iU, v) && v >= 0.0 && v <= 100.0) {
                obs.humidityPct = v;
            }
            if (fieldVal(iP, v) && v >= 600.0 && v <= 1100.0) {
                obs.pressureHpa = v;
                obs.pressureRef = 2; // PressureRef::Station
            }
            if (fieldVal(iR, v) && v >= 0.0 && v <= 200.0) {
                obs.precipMmH = v * 6.0;
            }

            if (obs.tempC.has_value() || obs.solarWm2.has_value() ||
                obs.windSpeedMs.has_value() || obs.humidityPct.has_value() ||
                obs.pressureHpa.has_value() || obs.precipMmH.has_value()) {
                out.push_back(std::move(obs));
            }
        }
        return !out.empty();
    }
};

// ============================================================================
// 3. Romania ANM (162 stations, EPSG:3857 -> WGS84, Temp + Wind + Hum + Pres)
// ============================================================================
class RomaniaAnmProvider final : public IStationProvider {
  public:
    std::string name() const override { return "ANM-RO"; }
    GeoBounds bounds() const override { return {43.5, 48.4, 20.1, 29.8}; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::Wind | VarMask::Humidity |
               VarMask::Pressure;
    }
    ProviderTier providerTier() const override {
        return ProviderTier::RegionalLazy;
    }
    QualityTier qualityTier() const override {
        return QualityTier::OfficialNMHS;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        std::string body;
        if (!http_utils::httpGetCached(
                "https://www.meteoromania.ro/wp-json/meteoapi/v2/starea-vremii",
                cachePathFor(cacheDir, "anm_ro.json"), kLiveTtlSeconds, body,
                20L)) {
            return false;
        }
        mini_json::JsonValue root;
        if (!mini_json::parseJson(body, root) || !root.isObject()) return false;

        int64_t globalTs = nowUtcSec();
        if (const auto *dv = root.field("date"); dv && dv->isString()) {
            globalTs = parseTimestampUtc(dv->asString(), 7200);
        }

        const auto *feats = root.field("features");
        if (!feats || !feats->isArray()) return false;

        out.reserve(feats->asArray()->size());
        for (const auto &f : *feats->asArray()) {
            const auto *coords = f.atPath("geometry.coordinates");
            const auto *props = f.field("properties");
            if (!coords || !coords->isArray() || coords->asArray()->size() < 2 ||
                !props || !props->isObject()) {
                continue;
            }
            double x = 0.0, y = 0.0;
            if (!parseJsonDouble(&(*coords->asArray())[0], x) ||
                !parseJsonDouble(&(*coords->asArray())[1], y)) {
                continue;
            }
            // Convert EPSG:3857 Web Mercator meters to WGS84 degrees
            const double lon = x * 180.0 / kWebMercatorOrigin;
            const double lat =
                (2.0 * std::atan(std::exp(y * kPi / kWebMercatorOrigin)) -
                 kPi * 0.5) *
                (180.0 / kPi);
            if (!validLatLon(lat, lon)) continue;

            const auto *nameV = props->field("nume");
            if (!nameV || !nameV->isString() || nameV->asString().empty()) {
                continue;
            }

            StationObs obs;
            obs.stationId = "ANM:" + nameV->asString();
            obs.latDeg = lat;
            obs.lonDeg = lon;
            obs.timestampSec = globalTs;
            obs.qualityTier = QualityTier::OfficialNMHS;

            double val = 0.0;
            if (parseJsonDouble(props->field("tempe"), val) && val >= -60.0 &&
                val <= 60.0) {
                obs.tempC = val;
            }
            if (parseJsonDouble(props->field("umezeala"), val) && val >= 0.0 &&
                val <= 100.0) {
                obs.humidityPct = val;
            }
            if (const auto *pv = props->field("presiunetext");
                pv && pv->isString()) {
                char *endPtr = nullptr;
                const double p = std::strtod(pv->asString().c_str(), &endPtr);
                if (endPtr != pv->asString().c_str() && std::isfinite(p) &&
                    p >= 850.0 && p <= 1100.0) {
                    obs.pressureHpa = p;
                }
            }
            if (const auto *vv = props->field("vant"); vv && vv->isString()) {
                const std::string &vs = vv->asString();
                if (vs.find("slab") != std::string::npos ||
                    vs.find("calm") != std::string::npos) {
                    obs.windSpeedMs = 0.0;
                } else {
                    char *endPtr = nullptr;
                    const double w = std::strtod(vs.c_str(), &endPtr);
                    if (endPtr != vs.c_str() && std::isfinite(w) && w >= 0.0 &&
                        w <= 100.0) {
                        obs.windSpeedMs = w;
                    }
                }
                const size_t colon = vs.rfind(':');
                if (colon != std::string::npos) {
                    if (auto deg = compassToDegrees(vs.substr(colon + 1))) {
                        obs.windDirDeg = *deg;
                    }
                }
            }

            if (obs.tempC.has_value() || obs.windSpeedMs.has_value() ||
                obs.humidityPct.has_value() || obs.pressureHpa.has_value()) {
                out.push_back(std::move(obs));
            }
        }
        return !out.empty();
    }
};

// ============================================================================
// 4. Spain MeteoGalicia (166 stations, Temp + Solar GHI + Wind + Hum + Pres)
// ============================================================================
class MeteoGaliciaProvider final : public IStationProvider {
  public:
    std::string name() const override { return "MeteoGalicia"; }
    GeoBounds bounds() const override { return {41.7, 43.9, -9.4, -6.6}; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::SolarGhi | VarMask::Wind |
               VarMask::Humidity | VarMask::Pressure | VarMask::Precip;
    }
    ProviderTier providerTier() const override {
        return ProviderTier::RegionalLazy;
    }
    QualityTier qualityTier() const override {
        return QualityTier::OfficialNMHS;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        struct Meta {
            double lat{0.0};
            double lon{0.0};
            double elev{0.0};
        };
        std::unordered_map<int64_t, Meta> metaById;
        {
            std::string catBody;
            if (!http_utils::httpGetCached(
                    "https://servizos.meteogalicia.gal/mgrss/observacion/"
                    "listaEstacionsMeteo.action",
                    cachePathFor(cacheDir, "meteogalicia_stations.json"),
                    kMetadataTtlSeconds, catBody, 20L)) {
                return false;
            }
            mini_json::JsonValue catRoot;
            if (!mini_json::parseJson(catBody, catRoot)) return false;
            const auto *list = catRoot.field("listaEstacionsMeteo");
            if (!list || !list->isArray()) return false;
            for (const auto &st : *list->asArray()) {
                const auto *idV = st.field("idEstacion");
                if (!idV) continue;
                double lat = 0.0, lon = 0.0, elev = 0.0;
                if (!parseJsonDouble(st.field("lat"), lat) ||
                    !parseJsonDouble(st.field("lon"), lon) ||
                    !validLatLon(lat, lon)) {
                    continue;
                }
                parseJsonDouble(st.field("altitude"), elev);
                metaById[idV->asInt64(0)] = Meta{lat, lon, elev};
            }
        }
        if (metaById.empty()) return false;

        std::string obsBody;
        if (!http_utils::httpGetCached(
                "https://servizos.meteogalicia.gal/mgrss/observacion/"
                "ultimos10minEstacionsMeteo.action",
                cachePathFor(cacheDir, "meteogalicia_10m.json"),
                kLiveTtlSeconds, obsBody, 20L)) {
            return false;
        }
        mini_json::JsonValue obsRoot;
        if (!mini_json::parseJson(obsBody, obsRoot)) return false;
        const auto *list = obsRoot.field("listUltimos10min");
        if (!list || !list->isArray()) return false;

        out.reserve(list->asArray()->size());
        for (const auto &st : *list->asArray()) {
            const auto *idV = st.field("idEstacion");
            if (!idV) continue;
            const int64_t id = idV->asInt64(0);
            const auto it = metaById.find(id);
            if (it == metaById.end()) continue;

            StationObs obs;
            obs.stationId = "MGAL:" + std::to_string(id);
            obs.latDeg = it->second.lat;
            obs.lonDeg = it->second.lon;
            obs.elevationM = it->second.elev;
            obs.hasElevation = true;
            obs.qualityTier = QualityTier::OfficialNMHS;
            if (const auto *tsV = st.field("instanteLecturaUTC");
                tsV && tsV->isString()) {
                obs.timestampSec = parseTimestampUtc(tsV->asString(), 0);
            } else {
                obs.timestampSec = nowUtcSec();
            }

            const auto *medidas = st.field("listaMedidas");
            if (!medidas || !medidas->isArray()) continue;
            for (const auto &m : *medidas->asArray()) {
                const auto *codeV = m.field("codigoParametro");
                if (!codeV || !codeV->isString()) continue;
                const auto *qcV = m.field("lnCodigoValidacion");
                if (qcV && qcV->asInt64(1) >= 3) continue; // invalid/erroneous

                double val = 0.0;
                if (!parseJsonDouble(m.field("valor"), val)) continue;
                if (val <= -9000.0) continue;

                const std::string &code = codeV->asString();
                if (code == "TA_AVG_1.5m" && val >= -50.0 && val <= 60.0) {
                    obs.tempC = val;
                } else if (code == "RS_AVG_1.5m") {
                    double wm2 = 0.0;
                    int64_t midTs = obs.timestampSec;
                    if (normalizeSolarWm2(val, SolarUnit::Wm2, 600,
                                          obs.timestampSec, wm2, midTs)) {
                        obs.solarWm2 = wm2;
                        obs.solarTimestampSec = midTs;
                    }
                } else if (code == "VV_AVG_10m" && val >= 0.0 && val <= 100.0) {
                    obs.windSpeedMs = val;
                } else if (code == "DV_AVG_10m" && val >= 0.0 && val <= 360.0) {
                    obs.windDirDeg = val;
                } else if (code == "HR_AVG_1.5m" && val >= 0.0 &&
                           val <= 100.0) {
                    obs.humidityPct = val;
                } else if (code == "PR_AVG_1.5m" && val >= 600.0 &&
                           val <= 1100.0) {
                    obs.pressureHpa = val;
                    obs.pressureRef = 2; // PressureRef::Station
                } else if (code == "PP_SUM_1.5m" && val >= 0.0 &&
                           val <= 200.0) {
                    obs.precipMmH = val * 6.0;
                }
            }

            if (obs.tempC.has_value() || obs.solarWm2.has_value() ||
                obs.windSpeedMs.has_value() || obs.humidityPct.has_value() ||
                obs.pressureHpa.has_value() || obs.precipMmH.has_value()) {
                out.push_back(std::move(obs));
            }
        }
        return !out.empty();
    }
};

// ============================================================================
// 5. Croatia DHMZ (~61 stations, XML, Temp + Wind + Humidity + Pressure)
// ============================================================================
class CroatiaDhmzProvider final : public IStationProvider {
  public:
    std::string name() const override { return "DHMZ-HR"; }
    GeoBounds bounds() const override { return {42.3, 46.6, 13.4, 19.5}; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::Wind | VarMask::Humidity |
               VarMask::Pressure;
    }
    ProviderTier providerTier() const override {
        return ProviderTier::RegionalLazy;
    }
    QualityTier qualityTier() const override {
        return QualityTier::OfficialNMHS;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        std::string xml;
        if (!http_utils::httpGetCached(
                "https://vrijeme.hr/hrvatska_n.xml",
                cachePathFor(cacheDir, "dhmz_hr.xml"), kLiveTtlSeconds, xml,
                20L)) {
            return false;
        }

        int64_t globalTs = nowUtcSec();
        {
            std::string datum, termin;
            if (extractXmlTag(xml, 0, xml.size(), "Datum", datum) &&
                extractXmlTag(xml, 0, xml.size(), "Termin", termin)) {
                int dd = 0, mm = 0, yyyy = 0, hh = 0;
                if (std::sscanf(datum.c_str(), "%d.%d.%d", &dd, &mm, &yyyy) ==
                        3 &&
                    std::sscanf(termin.c_str(), "%d", &hh) == 1) {
                    std::tm t{};
                    t.tm_year = yyyy - 1900;
                    t.tm_mon = mm - 1;
                    t.tm_mday = dd;
                    t.tm_hour = hh;
                    // DHMZ Termin is Croatia local time (CET = UTC+1, CEST = UTC+2).
                    // EU DST runs from last Sunday of March 02:00 CET to last Sunday of October 03:00 CEST.
                    auto dow = [](int y, int m, int d) {
                        static constexpr int t_[] = {0, 3, 2, 5, 0, 3, 5, 1, 4, 6, 2, 4};
                        if (m < 3) y -= 1;
                        return (y + y / 4 - y / 100 + y / 400 + t_[m - 1] + d) % 7;
                    };
                    bool isCest = false;
                    if (mm > 3 && mm < 10) {
                        isCest = true;
                    } else if (mm == 3) {
                        const int lastSun = 31 - dow(yyyy, 3, 31);
                        isCest = (dd > lastSun) || (dd == lastSun && hh >= 2);
                    } else if (mm == 10) {
                        const int lastSun = 31 - dow(yyyy, 10, 31);
                        isCest = (dd < lastSun) || (dd == lastSun && hh < 3);
                    }
                    const int64_t ep = static_cast<int64_t>(timegm(&t));
                    if (ep > 0) globalTs = ep - (isCest ? 7200 : 3600);
                }
            }
        }

        size_t pos = 0;
        while ((pos = xml.find("<Grad", pos)) != std::string::npos) {
            const size_t end = xml.find("</Grad>", pos);
            if (end == std::string::npos) break;

            std::string sName, sLat, sLon, sTemp, sVlaga, sTlak, sWind, sDir;
            extractXmlTag(xml, pos, end, "GradIme", sName);
            extractXmlTag(xml, pos, end, "Lat", sLat);
            extractXmlTag(xml, pos, end, "Lon", sLon);
            extractXmlTag(xml, pos, end, "Temp", sTemp);
            extractXmlTag(xml, pos, end, "Vlaga", sVlaga);
            extractXmlTag(xml, pos, end, "Tlak", sTlak);
            extractXmlTag(xml, pos, end, "VjetarBrzina", sWind);
            extractXmlTag(xml, pos, end, "VjetarSmjer", sDir);

            double lat = 0.0, lon = 0.0;
            if (!trim(sName).empty() && parseDoubleStrict(sLat, lat) &&
                parseDoubleStrict(sLon, lon) && validLatLon(lat, lon)) {
                StationObs obs;
                obs.stationId = "DHMZ:" + trim(sName);
                obs.latDeg = lat;
                obs.lonDeg = lon;
                obs.timestampSec = globalTs;
                obs.qualityTier = QualityTier::OfficialNMHS;

                double val = 0.0;
                if (parseDoubleStrict(sTemp, val) && val >= -50.0 &&
                    val <= 60.0) {
                    obs.tempC = val;
                }
                if (parseDoubleStrict(sWind, val) && val >= 0.0 &&
                    val <= 100.0) {
                    obs.windSpeedMs = val;
                }
                if (auto deg = compassToDegrees(sDir)) {
                    obs.windDirDeg = *deg;
                }
                if (parseDoubleStrict(sVlaga, val) && val >= 0.0 &&
                    val <= 100.0) {
                    obs.humidityPct = val;
                }
                if (parseDoubleStrict(sTlak, val) && val >= 850.0 &&
                    val <= 1100.0) {
                    obs.pressureHpa = val;
                    obs.pressureRef = 1; // PressureRef::Mslp
                }

                if (obs.tempC.has_value() || obs.windSpeedMs.has_value() ||
                    obs.humidityPct.has_value() || obs.pressureHpa.has_value()) {
                    out.push_back(std::move(obs));
                }
            }
            pos = end + 7;
        }
        return !out.empty();
    }
};

// ============================================================================
// 6. Iceland IMO (2-tile CoverageJSON cube, ~141 stations, Temp + Solar + Wind)
// ============================================================================
class IcelandImoProvider final : public IStationProvider {
  public:
    std::string name() const override { return "IMO-IS"; }
    GeoBounds bounds() const override { return {63.2, 66.7, -24.7, -13.3}; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::SolarGhi | VarMask::Wind |
               VarMask::Humidity | VarMask::Pressure;
    }
    ProviderTier providerTier() const override {
        return ProviderTier::RegionalLazy;
    }
    QualityTier qualityTier() const override {
        return QualityTier::OfficialNMHS;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        const int64_t targetTs = ((nowUtcSec() - 1200) / 600) * 600;
        const std::string isoTs = formatUtcIso(targetTs);

        static const char *kTiles[2] = {"-25,63,-19,67", "-19,63,-13,67"};
        std::unordered_map<std::string, StationObs> dedup;

        for (int i = 0; i < 2; ++i) {
            const std::string url =
                "https://api.vedur.is/weather/rodeo/collections/10min/cube?"
                "bbox=" +
                std::string(kTiles[i]) +
                "&parameter-name=t,f,d,rh,p,radgl&datetime=" + isoTs +
                "&f=CoverageJSON";
            std::string body;
            if (!http_utils::httpGetCached(
                    url,
                    cachePathFor(cacheDir,
                                 "imo_is_tile_" + std::to_string(i) + ".json"),
                    kLiveTtlSeconds, body, 20L)) {
                continue;
            }
            mini_json::JsonValue root;
            if (!mini_json::parseJson(body, root)) continue;
            const auto *covs = root.field("coverages");
            if (!covs || !covs->isArray()) continue;

            for (const auto &cov : *covs->asArray()) {
                const auto *idV = cov.field("id");
                if (!idV || !idV->isString() || idV->asString().empty()) {
                    continue;
                }
                double lon = 0.0, lat = 0.0;
                if (!parseJsonDouble(cov.atPath("domain.axes.x.values.0"),
                                     lon) ||
                    !parseJsonDouble(cov.atPath("domain.axes.y.values.0"),
                                     lat) ||
                    !validLatLon(lat, lon)) {
                    continue;
                }

                StationObs obs;
                obs.stationId = "IMO:" + idV->asString();
                obs.latDeg = lat;
                obs.lonDeg = lon;
                obs.qualityTier = QualityTier::OfficialNMHS;
                if (const auto *tv = cov.atPath("domain.axes.t.values.0");
                    tv && tv->isString()) {
                    obs.timestampSec = parseTimestampUtc(tv->asString(), 0);
                } else {
                    obs.timestampSec = targetTs;
                }

                double val = 0.0;
                if (parseJsonDouble(cov.atPath("ranges.t.values.0"), val) &&
                    val >= -50.0 && val <= 50.0) {
                    obs.tempC = val;
                }
                if (parseJsonDouble(cov.atPath("ranges.radgl.values.0"), val)) {
                    double wm2 = 0.0;
                    int64_t midTs = obs.timestampSec;
                    if (normalizeSolarWm2(val, SolarUnit::Wm2, 600,
                                          obs.timestampSec, wm2, midTs)) {
                        obs.solarWm2 = wm2;
                        obs.solarTimestampSec = midTs;
                    }
                }
                if (parseJsonDouble(cov.atPath("ranges.f.values.0"), val) &&
                    val >= 0.0 && val <= 100.0) {
                    obs.windSpeedMs = val;
                }
                if (parseJsonDouble(cov.atPath("ranges.d.values.0"), val) &&
                    val >= 0.0 && val <= 360.0) {
                    obs.windDirDeg = val;
                }
                if (parseJsonDouble(cov.atPath("ranges.rh.values.0"), val) &&
                    val >= 0.0 && val <= 100.0) {
                    obs.humidityPct = val;
                }
                if (parseJsonDouble(cov.atPath("ranges.p.values.0"), val) &&
                    val >= 850.0 && val <= 1100.0) {
                    obs.pressureHpa = val;
                    obs.pressureRef = 1; // PressureRef::Mslp
                }

                if (obs.tempC.has_value() || obs.solarWm2.has_value() ||
                    obs.windSpeedMs.has_value() ||
                    obs.humidityPct.has_value() || obs.pressureHpa.has_value()) {
                    dedup[obs.stationId] = std::move(obs);
                }
            }
        }

        out.reserve(dedup.size());
        for (auto &kv : dedup) out.push_back(std::move(kv.second));
        return !out.empty();
    }
};

// ============================================================================
// 7. Ireland Met Eireann (EDR GeoJSON, 21 stations, Temp + Solar + Wind)
// ============================================================================
class IrelandMetEireannProvider final : public IStationProvider {
  public:
    std::string name() const override { return "MetEireann"; }
    GeoBounds bounds() const override { return {51.3, 55.5, -10.7, -5.8}; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::SolarGhi | VarMask::Wind |
               VarMask::Humidity | VarMask::Pressure | VarMask::Precip;
    }
    ProviderTier providerTier() const override {
        return ProviderTier::RegionalLazy;
    }
    QualityTier qualityTier() const override {
        return QualityTier::OfficialNMHS;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        const std::string sinceIso = formatUtcIso(nowUtcSec() - 2 * 3600);
        const std::string url =
            "https://opendata2.met.ie/edr/collections/"
            "observations-swob-nrt-60min/items?f=GeoJSON&datetime=" +
            sinceIso + "/..&limit=2000";

        std::string body;
        if (!http_utils::httpGetCached(
                url, cachePathFor(cacheDir, "met_ie_60m.json"), kLiveTtlSeconds,
                body, 20L)) {
            return false;
        }
        mini_json::JsonValue root;
        if (!mini_json::parseJson(body, root)) return false;
        const auto *feats = root.field("features");
        if (!feats || !feats->isArray()) return false;

        struct StAccum {
            StationObs obs;
            std::unordered_map<std::string, int64_t> paramTs;
        };
        std::unordered_map<std::string, StAccum> byStation;

        for (const auto &f : *feats->asArray()) {
            const auto *props = f.field("properties");
            const auto *coords = f.atPath("geometry.coordinates");
            if (!props || !props->isObject() || !coords || !coords->isArray() ||
                coords->asArray()->size() < 2) {
                continue;
            }
            const auto *stIdV = props->field("station_id");
            const auto *pNameV = props->field("parameter_name");
            if (!stIdV || !pNameV || !pNameV->isString()) continue;

            double val = 0.0;
            if (!parseJsonDouble(props->field("value_num"), val)) continue;

            double lon = 0.0, lat = 0.0;
            if (!parseJsonDouble(&(*coords->asArray())[0], lon) ||
                !parseJsonDouble(&(*coords->asArray())[1], lat) ||
                !validLatLon(lat, lon)) {
                continue;
            }

            const std::string stKey =
                "METIE:" + std::to_string(stIdV->asInt64(0));
            const std::string &pName = pNameV->asString();
            int64_t ts = nowUtcSec();
            if (const auto *tsV = props->field("observed_at");
                tsV && tsV->isString()) {
                ts = parseTimestampUtc(tsV->asString(), 0);
            }

            auto &acc = byStation[stKey];
            if (acc.obs.stationId.empty()) {
                acc.obs.stationId = stKey;
                acc.obs.latDeg = lat;
                acc.obs.lonDeg = lon;
                acc.obs.qualityTier = QualityTier::OfficialNMHS;
            }
            auto &prevTs = acc.paramTs[pName];
            if (ts < prevTs) continue;
            prevTs = ts;
            if (ts > acc.obs.timestampSec) acc.obs.timestampSec = ts;

            if (pName == "air_temperature" && val >= -40.0 && val <= 50.0) {
                acc.obs.tempC = val;
            } else if (pName == "global_solar_radiation_energy") {
                // Met Eireann hourly solar energy is in J/cm^2 (= 10 kJ/m^2)
                double wm2 = 0.0;
                int64_t midTs = ts;
                if (normalizeSolarWm2(val * 10.0, SolarUnit::KjM2, 3600, ts,
                                      wm2, midTs)) {
                    acc.obs.solarWm2 = wm2;
                    acc.obs.solarTimestampSec = midTs;
                }
            } else if (pName == "wind_speed" && val >= 0.0 && val <= 200.0) {
                // Met Eireann wind_speed is in knots
                acc.obs.windSpeedMs = val * kKnotsToMs;
            } else if (pName == "wind_direction" && val >= 0.0 &&
                       val <= 360.0) {
                acc.obs.windDirDeg = val;
            } else if (pName == "relative_humidity" && val >= 0.0 &&
                       val <= 100.0) {
                acc.obs.humidityPct = val;
            } else if (pName == "air_pressure" && val >= 850.0 &&
                       val <= 1100.0) {
                acc.obs.pressureHpa = val;
                acc.obs.pressureRef = 1; // PressureRef::Mslp
            } else if (pName == "precipitation_amount" && val >= 0.0 &&
                       val <= 200.0) {
                acc.obs.precipMmH = val;
            }
        }

        out.reserve(byStation.size());
        for (auto &kv : byStation) {
            auto &o = kv.second.obs;
            if (o.tempC.has_value() || o.solarWm2.has_value() ||
                o.windSpeedMs.has_value() || o.humidityPct.has_value() ||
                o.pressureHpa.has_value() || o.precipMmH.has_value()) {
                out.push_back(std::move(o));
            }
        }
        return !out.empty();
    }
};

// ============================================================================
// 8. Finland FMI (~187 weather + ~14 radiation stations via WFS multipoint)
// ============================================================================
class FinlandFmiProvider final : public IStationProvider {
  public:
    std::string name() const override { return "FMI-FI"; }
    GeoBounds bounds() const override { return {59.4, 70.2, 19.0, 31.6}; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::SolarGhi | VarMask::Wind |
               VarMask::Humidity | VarMask::Pressure;
    }
    ProviderTier providerTier() const override {
        return ProviderTier::RegionalLazy;
    }
    QualityTier qualityTier() const override {
        return QualityTier::OfficialNMHS;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        const std::string sinceIso = formatUtcIso(nowUtcSec() - 90 * 60);

        struct Key {
            std::string coordKey;
            StationObs obs;
        };
        std::unordered_map<std::string, StationObs> byCoord;

        auto coordKeyOf = [](double lat, double lon) -> std::string {
            char buf[48];
            std::snprintf(buf, sizeof(buf), "%.4f,%.4f", lat, lon);
            return std::string(buf);
        };

        auto parseMultipoint =
            [&](const std::string &xml, bool isRadiation) -> void {
            std::string posBlock, tupBlock;
            if (!extractXmlTag(xml, 0, xml.size(), "gmlcov:positions",
                               posBlock) ||
                !extractXmlTag(xml, 0, xml.size(),
                               "gml:doubleOrNilReasonTupleList", tupBlock)) {
                return;
            }

            std::istringstream pss(posBlock);
            std::istringstream tss(tupBlock);
            std::string pLine, tLine;
            while (std::getline(pss, pLine) && std::getline(tss, tLine)) {
                double lat = 0.0, lon = 0.0;
                int64_t ep = 0;
                {
                    std::istringstream pl(pLine);
                    if (!(pl >> lat >> lon >> ep)) continue;
                }
                if (!validLatLon(lat, lon)) continue;

                const std::string ck = coordKeyOf(lat, lon);
                auto &obs = byCoord[ck];
                if (obs.stationId.empty()) {
                    obs.stationId = "FMI:" + ck;
                    obs.latDeg = lat;
                    obs.lonDeg = lon;
                    obs.qualityTier = QualityTier::OfficialNMHS;
                }

                std::istringstream tl(tLine);
                if (!isRadiation) {
                    if (ep < obs.timestampSec) continue;
                    std::string sT, sWs, sWd, sRh, sP;
                    if (!(tl >> sT >> sWs >> sWd >> sRh >> sP)) continue;
                    double v = 0.0;
                    bool any = false;
                    if (parseDoubleStrict(sT, v) && v >= -60.0 && v <= 50.0) {
                        obs.tempC = v;
                        any = true;
                    }
                    if (parseDoubleStrict(sWs, v) && v >= 0.0 && v <= 100.0) {
                        obs.windSpeedMs = v;
                        any = true;
                    }
                    if (parseDoubleStrict(sWd, v) && v >= 0.0 && v <= 360.0) {
                        obs.windDirDeg = v;
                    }
                    if (parseDoubleStrict(sRh, v) && v >= 0.0 && v <= 100.0) {
                        obs.humidityPct = v;
                    }
                    if (parseDoubleStrict(sP, v) && v >= 850.0 && v <= 1100.0) {
                        obs.pressureHpa = v;
                        obs.pressureRef = 1; // PressureRef::Mslp
                    }
                    if (any && ep > obs.timestampSec) obs.timestampSec = ep;
                } else {
                    std::string sRad;
                    if (!(tl >> sRad)) continue;
                    double v = 0.0;
                    if (parseDoubleStrict(sRad, v)) {
                        double wm2 = 0.0;
                        int64_t midTs = ep;
                        if (normalizeSolarWm2(v, SolarUnit::Wm2, 60, ep, wm2,
                                              midTs)) {
                            obs.solarWm2 = wm2;
                            obs.solarTimestampSec = midTs;
                            if (ep > obs.timestampSec) obs.timestampSec = ep;
                        }
                    }
                }
            }
        };

        std::string wxXml;
        const std::string wxUrl =
            "https://opendata.fmi.fi/wfs?service=WFS&version=2.0.0&"
            "request=getFeature&storedquery_id=fmi::observations::weather::"
            "multipointcoverage&bbox=19,59,32,71&parameters=t2m,ws_10min,"
            "wd_10min,rh,p_sea&starttime=" +
            sinceIso + "&timestep=60";
        if (http_utils::httpGetCached(
                wxUrl, cachePathFor(cacheDir, "fmi_weather.xml"),
                kLiveTtlSeconds, wxXml, 25L)) {
            parseMultipoint(wxXml, false);
        }

        std::string radXml;
        const std::string radUrl =
            "https://opendata.fmi.fi/wfs?service=WFS&version=2.0.0&"
            "request=getFeature&storedquery_id=fmi::observations::radiation::"
            "multipointcoverage&bbox=19,59,32,71&parameters=GLOB_1MIN&"
            "starttime=" +
            sinceIso + "&timestep=60";
        if (http_utils::httpGetCached(
                radUrl, cachePathFor(cacheDir, "fmi_radiation.xml"),
                kLiveTtlSeconds, radXml, 25L)) {
            parseMultipoint(radXml, true);
        }

        out.reserve(byCoord.size());
        for (auto &kv : byCoord) {
            auto &o = kv.second;
            if (o.tempC.has_value() || o.solarWm2.has_value() ||
                o.windSpeedMs.has_value() || o.humidityPct.has_value() ||
                o.pressureHpa.has_value()) {
                out.push_back(std::move(o));
            }
        }
        return !out.empty();
    }
};

// ============================================================================
// 9. Belgium RMI/KMI (14 AWS stations with Solar GHI via WFS GeoJSON)
// ============================================================================
class BelgiumRmiProvider final : public IStationProvider {
  public:
    std::string name() const override { return "RMI-BE"; }
    GeoBounds bounds() const override { return {49.4, 51.6, 2.5, 6.5}; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::SolarGhi | VarMask::Wind |
               VarMask::Humidity | VarMask::Pressure | VarMask::Precip;
    }
    ProviderTier providerTier() const override {
        return ProviderTier::RegionalLazy;
    }
    QualityTier qualityTier() const override {
        return QualityTier::OfficialNMHS;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        const std::string sinceIso = formatUtcIso(nowUtcSec() - 40 * 60);
        const std::string url =
            "https://opendata.meteo.be/service/aws/wfs?service=WFS&"
            "version=2.0.0&request=GetFeature&typeNames=aws:aws_10min&"
            "outputFormat=application/json&cql_filter=timestamp%3E%27" +
            sinceIso + "%27";

        std::string body;
        if (!http_utils::httpGetCached(
                url, cachePathFor(cacheDir, "rmi_be_10m.json"), kLiveTtlSeconds,
                body, 20L)) {
            return false;
        }
        mini_json::JsonValue root;
        if (!mini_json::parseJson(body, root)) return false;
        const auto *feats = root.field("features");
        if (!feats || !feats->isArray()) return false;

        std::unordered_map<std::string, StationObs> latestByCode;
        for (const auto &f : *feats->asArray()) {
            const auto *props = f.field("properties");
            const auto *coords = f.atPath("geometry.coordinates");
            if (!props || !props->isObject() || !coords || !coords->isArray() ||
                coords->asArray()->size() < 2) {
                continue;
            }
            const auto *codeV = props->field("code");
            if (!codeV) continue;

            double lon = 0.0, lat = 0.0;
            if (!parseJsonDouble(&(*coords->asArray())[0], lon) ||
                !parseJsonDouble(&(*coords->asArray())[1], lat) ||
                !validLatLon(lat, lon)) {
                continue;
            }

            int64_t ts = nowUtcSec();
            if (const auto *tsV = props->field("timestamp");
                tsV && tsV->isString()) {
                ts = parseTimestampUtc(tsV->asString(), 0);
            }

            const std::string key = "RMI:" + std::to_string(codeV->asInt64(0));
            auto it = latestByCode.find(key);
            if (it != latestByCode.end() && ts < it->second.timestampSec) {
                continue;
            }

            StationObs obs;
            obs.stationId = key;
            obs.latDeg = lat;
            obs.lonDeg = lon;
            obs.timestampSec = ts;
            obs.qualityTier = QualityTier::OfficialNMHS;

            double val = 0.0;
            if (parseJsonDouble(props->field("temp_dry_shelter_avg"), val) &&
                val >= -50.0 && val <= 60.0) {
                obs.tempC = val;
            }
            if (parseJsonDouble(props->field("short_wave_from_sky_avg"), val)) {
                double wm2 = 0.0;
                int64_t midTs = ts;
                if (normalizeSolarWm2(val, SolarUnit::Wm2, 600, ts, wm2,
                                      midTs)) {
                    obs.solarWm2 = wm2;
                    obs.solarTimestampSec = midTs;
                }
            }
            if (parseJsonDouble(props->field("wind_speed_10m"), val) &&
                val >= 0.0 && val <= 100.0) {
                obs.windSpeedMs = val;
            } else if (parseJsonDouble(props->field("wind_speed_avg_30m"),
                                       val) &&
                       val >= 0.0 && val <= 100.0) {
                obs.windSpeedMs = val;
            }
            if (parseJsonDouble(props->field("wind_direction"), val) &&
                val >= 0.0 && val <= 360.0) {
                obs.windDirDeg = val;
            }
            if (parseJsonDouble(props->field("humidity_rel_shelter_avg"),
                                val) &&
                val >= 0.0 && val <= 100.0) {
                obs.humidityPct = val;
            }
            if (parseJsonDouble(props->field("pressure"), val) &&
                val >= 850.0 && val <= 1100.0) {
                obs.pressureHpa = val;
                obs.pressureRef = 1; // PressureRef::Mslp
            }
            if (parseJsonDouble(props->field("precip_quantity"), val) &&
                val >= 0.0 && val <= 200.0) {
                obs.precipMmH = val * 6.0;
            }

            if (obs.tempC.has_value() || obs.solarWm2.has_value() ||
                obs.windSpeedMs.has_value() || obs.humidityPct.has_value() ||
                obs.pressureHpa.has_value() || obs.precipMmH.has_value()) {
                latestByCode[key] = std::move(obs);
            }
        }

        out.reserve(latestByCode.size());
        for (auto &kv : latestByCode) out.push_back(std::move(kv.second));
        return !out.empty();
    }
};

// ============================================================================
// 10. Italy Alto Adige / Sudtirol SIAG (~124 stations, Temp + Solar + Wind)
// ============================================================================
class AltoAdigeSiagProvider final : public IStationProvider {
  public:
    std::string name() const override { return "AltoAdige-SIAG"; }
    GeoBounds bounds() const override { return {46.1, 47.2, 10.3, 12.6}; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::SolarGhi | VarMask::Wind |
               VarMask::Humidity | VarMask::Pressure | VarMask::Snow;
    }
    ProviderTier providerTier() const override {
        return ProviderTier::RegionalLazy;
    }
    QualityTier qualityTier() const override {
        return QualityTier::OfficialNMHS;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        std::string body;
        if (!http_utils::httpGetCached(
                "https://weather.services.siag.it/api/v2/station",
                cachePathFor(cacheDir, "altoadige_siag.json"), kLiveTtlSeconds,
                body, 20L)) {
            return false;
        }
        mini_json::JsonValue root;
        if (!mini_json::parseJson(body, root)) return false;
        const auto *rows = root.field("rows");
        if (!rows || !rows->isArray()) return false;

        out.reserve(rows->asArray()->size());
        for (const auto &r : *rows->asArray()) {
            const auto *codeV = r.field("code");
            if (!codeV || !codeV->isString() || codeV->asString().empty()) {
                continue;
            }
            double lat = 0.0, lon = 0.0;
            if (!parseJsonDouble(r.field("latitude"), lat, true) ||
                !parseJsonDouble(r.field("longitude"), lon, true) ||
                !validLatLon(lat, lon)) {
                continue;
            }

            StationObs obs;
            obs.stationId = "BZ:" + codeV->asString();
            obs.latDeg = lat;
            obs.lonDeg = lon;
            obs.qualityTier = QualityTier::OfficialNMHS;

            double val = 0.0;
            if (parseJsonDouble(r.field("altitude"), val, true)) {
                obs.elevationM = val;
                obs.hasElevation = true;
            }
            if (const auto *tsV = r.field("lastUpdated");
                tsV && tsV->isString()) {
                const std::string &tsStr = tsV->asString();
                const size_t tPos = tsStr.find('T');
                const bool hasTz =
                    tsStr.find('Z') != std::string::npos ||
                    (tPos != std::string::npos &&
                     (tsStr.find('+', tPos) != std::string::npos ||
                      tsStr.find('-', tPos) != std::string::npos));
                obs.timestampSec = hasTz ? parseTimestampUtc(tsStr, 0)
                                         : parseLocalEuTimestamp(tsStr);
            } else {
                obs.timestampSec = nowUtcSec();
            }

            if (parseJsonDouble(r.field("t"), val, true) && val >= -50.0 &&
                val <= 55.0) {
                obs.tempC = val;
            }
            if (parseJsonDouble(r.field("gs"), val, true)) {
                double wm2 = 0.0;
                int64_t midTs = obs.timestampSec;
                if (normalizeSolarWm2(val, SolarUnit::Wm2, 600,
                                      obs.timestampSec, wm2, midTs)) {
                    obs.solarWm2 = wm2;
                    obs.solarTimestampSec = midTs;
                }
            }
            // SIAG wind speed `ff` is in km/h
            if (parseJsonDouble(r.field("ff"), val, true) && val >= 0.0 &&
                val <= 350.0) {
                obs.windSpeedMs = val / 3.6;
            }
            if (const auto *ddV = r.field("dd"); ddV && ddV->isString()) {
                if (auto deg = compassToDegrees(ddV->asString())) {
                    obs.windDirDeg = *deg;
                }
            }
            if (parseJsonDouble(r.field("rh"), val, true) && val >= 0.0 &&
                val <= 100.0) {
                obs.humidityPct = val;
            }
            if (parseJsonDouble(r.field("p"), val, true) && val >= 850.0 &&
                val <= 1100.0) {
                obs.pressureHpa = val;
                obs.pressureRef = 1; // PressureRef::Mslp
            }
            if (parseJsonDouble(r.field("hs"), val, true) && val >= 0.0 &&
                val <= 1000.0) {
                obs.snowCm = val;
            }

            if (obs.tempC.has_value() || obs.solarWm2.has_value() ||
                obs.windSpeedMs.has_value() || obs.humidityPct.has_value() ||
                obs.pressureHpa.has_value() || obs.snowCm.has_value()) {
                out.push_back(std::move(obs));
            }
        }
        return !out.empty();
    }
};

// ============================================================================
// 11. Italy ARPA Lombardia (Socrata OpenData, ~250+ stations, Temp/Solar/Wind)
// ============================================================================
class LombardiaArpaProvider final : public IStationProvider {
  public:
    std::string name() const override { return "ARPA-Lombardia"; }
    GeoBounds bounds() const override { return {44.6, 46.7, 8.4, 11.5}; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::SolarGhi | VarMask::Wind |
               VarMask::Humidity | VarMask::Precip | VarMask::Snow;
    }
    ProviderTier providerTier() const override {
        return ProviderTier::RegionalLazy;
    }
    QualityTier qualityTier() const override {
        return QualityTier::OfficialNMHS;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        enum class SensorKind {
            Unknown,
            Temp,
            Solar,
            WindSpeed,
            WindDir,
            Humidity,
            Precip,
            Snow
        };
        struct SensorMeta {
            std::string stationId;
            double lat{0.0};
            double lon{0.0};
            double elev{0.0};
            SensorKind kind{SensorKind::Unknown};
        };

        std::unordered_map<std::string, SensorMeta> sensorMap;
        {
            std::string catBody;
            if (!http_utils::httpGetCached(
                    "https://www.dati.lombardia.it/resource/nf78-nj6b.json?"
                    "$limit=5000&storico=N",
                    cachePathFor(cacheDir, "arpa_lombardia_sensors.json"),
                    kMetadataTtlSeconds, catBody, 25L)) {
                return false;
            }
            mini_json::JsonValue catRoot;
            if (!mini_json::parseJson(catBody, catRoot) || !catRoot.isArray()) {
                return false;
            }
            for (const auto &s : *catRoot.asArray()) {
                const auto *sidV = s.field("idsensore");
                const auto *stV = s.field("idstazione");
                const auto *tipV = s.field("tipologia");
                if (!sidV || !sidV->isString() || !stV || !stV->isString() ||
                    !tipV || !tipV->isString()) {
                    continue;
                }
                const std::string &tip = tipV->asString();
                SensorKind kind = SensorKind::Unknown;
                if (tip == "Temperatura") {
                    kind = SensorKind::Temp;
                } else if (tip == "Radiazione Globale") {
                    kind = SensorKind::Solar;
                } else if (tip.find("Velocit") != std::string::npos &&
                           tip.find("Vento") != std::string::npos) {
                    kind = SensorKind::WindSpeed;
                } else if (tip == "Direzione Vento") {
                    kind = SensorKind::WindDir;
                } else if (tip.find("Umidit") != std::string::npos) {
                    kind = SensorKind::Humidity;
                } else if (tip == "Precipitazione") {
                    kind = SensorKind::Precip;
                } else if (tip == "Altezza Neve") {
                    kind = SensorKind::Snow;
                } else {
                    continue;
                }

                double lat = 0.0, lon = 0.0, elev = 0.0;
                if (!parseJsonDouble(s.field("lat"), lat) ||
                    !parseJsonDouble(s.field("lng"), lon) ||
                    !validLatLon(lat, lon)) {
                    continue;
                }
                parseJsonDouble(s.field("quota"), elev);
                sensorMap[sidV->asString()] =
                    SensorMeta{stV->asString(), lat, lon, elev, kind};
            }
        }
        if (sensorMap.empty()) return false;

        const std::string sinceIso = formatUtcIsoNoZ(nowUtcSec() - 4 * 3600);
        const std::string obsUrl =
            "https://www.dati.lombardia.it/resource/647i-nhxk.json?"
            "$where=data%3E%27" +
            sinceIso + "%27&$order=data%20DESC&$limit=50000";

        std::string obsBody;
        if (!http_utils::httpGetCached(
                obsUrl, cachePathFor(cacheDir, "arpa_lombardia_obs.json"),
                kLiveTtlSeconds, obsBody, 25L)) {
            return false;
        }
        mini_json::JsonValue obsRoot;
        if (!mini_json::parseJson(obsBody, obsRoot) || !obsRoot.isArray()) {
            return false;
        }

        struct Reading {
            double val{0.0};
            int64_t ts{0};
        };
        std::unordered_map<std::string, Reading> latestBySensor;

        for (const auto &row : *obsRoot.asArray()) {
            const auto *sidV = row.field("idsensore");
            if (!sidV || !sidV->isString()) continue;
            if (sensorMap.find(sidV->asString()) == sensorMap.end()) continue;

            if (const auto *statoV = row.field("stato");
                statoV && statoV->isString() && statoV->asString() != "VA") {
                continue;
            }
            double val = 0.0;
            if (!parseJsonDouble(row.field("valore"), val) || val <= -900.0) {
                continue;
            }
            int64_t ts = nowUtcSec();
            if (const auto *dv = row.field("data"); dv && dv->isString()) {
                // ARPA Lombardia Socrata timestamps are local Italy time (CET/CEST)
                ts = parseLocalEuTimestamp(dv->asString());
            }
            auto &cur = latestBySensor[sidV->asString()];
            if (ts >= cur.ts) {
                cur.val = val;
                cur.ts = ts;
            }
        }

        std::unordered_map<std::string, StationObs> byStation;
        for (const auto &kv : latestBySensor) {
            const auto metaIt = sensorMap.find(kv.first);
            if (metaIt == sensorMap.end()) continue;
            const auto &meta = metaIt->second;
            const double val = kv.second.val;
            const int64_t ts = kv.second.ts;

            const std::string key = "ARPALO:" + meta.stationId;
            auto &obs = byStation[key];
            if (obs.stationId.empty()) {
                obs.stationId = key;
                obs.latDeg = meta.lat;
                obs.lonDeg = meta.lon;
                obs.elevationM = meta.elev;
                obs.hasElevation = true;
                obs.qualityTier = QualityTier::OfficialNMHS;
            }
            if (ts > obs.timestampSec) obs.timestampSec = ts;

            switch (meta.kind) {
            case SensorKind::Temp:
                if (val >= -50.0 && val <= 55.0) {
                    obs.tempC = val;
                    obs.tempTimestampSec = ts;
                }
                break;
            case SensorKind::Solar: {
                double wm2 = 0.0;
                int64_t midTs = ts;
                if (normalizeSolarWm2(val, SolarUnit::Wm2, 600, ts, wm2,
                                      midTs)) {
                    obs.solarWm2 = wm2;
                    obs.solarTimestampSec = midTs;
                }
                break;
            }
            case SensorKind::WindSpeed:
                if (val >= 0.0 && val <= 100.0) {
                    obs.windSpeedMs = val;
                    obs.windTimestampSec = ts;
                }
                break;
            case SensorKind::WindDir:
                if (val >= 0.0 && val <= 360.0) obs.windDirDeg = val;
                break;
            case SensorKind::Humidity:
                if (val >= 0.0 && val <= 100.0) obs.humidityPct = val;
                break;
            case SensorKind::Precip:
                if (val >= 0.0 && val <= 200.0) obs.precipMmH = val * 6.0;
                break;
            case SensorKind::Snow:
                if (val >= 0.0 && val <= 1000.0) obs.snowCm = val;
                break;
            case SensorKind::Unknown:
                break;
            }
        }

        out.reserve(byStation.size());
        for (auto &kv : byStation) {
            auto &o = kv.second;
            if (o.tempC.has_value() || o.solarWm2.has_value() ||
                o.windSpeedMs.has_value() || o.humidityPct.has_value() ||
                o.precipMmH.has_value() || o.snowCm.has_value()) {
                out.push_back(std::move(o));
            }
        }
        return !out.empty();
    }
};

// ============================================================================
// 12. Italy MeteoTrentino (getHumidexJson, ~13 stations, Temp)
// ============================================================================
class TrentinoMeteoProvider final : public IStationProvider {
  public:
    std::string name() const override { return "MeteoTrentino"; }
    GeoBounds bounds() const override { return {45.6, 46.6, 10.4, 12.0}; }
    VarMask supportedVars() const override { return VarMask::Temp; }
    ProviderTier providerTier() const override {
        return ProviderTier::RegionalLazy;
    }
    QualityTier qualityTier() const override {
        return QualityTier::OfficialNMHS;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        std::string body;
        if (!http_utils::httpGetCached(
                "https://dati.meteotrentino.it/service.asmx/getHumidexJson",
                cachePathFor(cacheDir, "trentino_humidex.json"),
                kLiveTtlSeconds, body, 20L)) {
            return false;
        }
        mini_json::JsonValue root;
        if (!mini_json::parseJson(body, root) || !root.isArray()) return false;

        out.reserve(root.asArray()->size());
        for (const auto &item : *root.asArray()) {
            const auto *idV = item.field("id");
            if (!idV || !idV->isString() || idV->asString().empty()) continue;

            double lat = 0.0, lon = 0.0, temp = 0.0;
            if (!parseJsonDouble(item.field("lat"), lat, true) ||
                !parseJsonDouble(item.field("lon"), lon, true) ||
                !validLatLon(lat, lon) ||
                !parseJsonDouble(item.field("temperatura"), temp, true) ||
                temp < -50.0 || temp > 55.0) {
                continue;
            }

            StationObs obs;
            obs.stationId = "TN:" + idV->asString();
            obs.latDeg = lat;
            obs.lonDeg = lon;
            obs.tempC = temp;
            obs.qualityTier = QualityTier::OfficialNMHS;

            double elev = 0.0;
            if (parseJsonDouble(item.field("quota"), elev, true)) {
                obs.elevationM = elev;
                obs.hasElevation = true;
            }
            if (const auto *tsV = item.field("datetime");
                tsV && tsV->isString()) {
                const std::string &tsStr = tsV->asString();
                const size_t tPos = tsStr.find('T');
                const bool hasTz =
                    tsStr.find('Z') != std::string::npos ||
                    (tPos != std::string::npos &&
                     (tsStr.find('+', tPos) != std::string::npos ||
                      tsStr.find('-', tPos) != std::string::npos));
                obs.timestampSec = hasTz ? parseTimestampUtc(tsStr, 0)
                                         : parseLocalEuTimestamp(tsStr);
            } else {
                obs.timestampSec = nowUtcSec();
            }
            out.push_back(std::move(obs));
        }
        return !out.empty();
    }
};

// ============================================================================
// 13. France — Météo-France SYNOP (Zero-auth Opendatasoft + optional
//     METEOFRANCE_API_KEY portail-api 6-min / hourly observations)
// ============================================================================
class MeteoFranceSynopProvider final : public IStationProvider {
  public:
    std::string name() const override { return "MeteoFrance-SYNOP"; }
    GeoBounds bounds() const override { return {41.0, 51.5, -5.5, 10.0}; }
    ProviderTier providerTier() const override {
        return ProviderTier::RegionalLazy;
    }
    QualityTier qualityTier() const override {
        return QualityTier::OfficialNMHS;
    }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::Wind | VarMask::Humidity |
               VarMask::Pressure;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        const fs::path baseDir =
            cacheDir.empty() ? fs::path(".cache/data") : fs::path(cacheDir);
        const fs::path mfDir = baseDir / "eu_extra" / "meteofrance";
        std::error_code ec;
        fs::create_directories(mfDir, ec);

        // 1. Optional Météo-France portail-api (6-min / hourly) when
        //    METEOFRANCE_API_KEY is configured in environment.
        if (const char *envKey = std::getenv("METEOFRANCE_API_KEY");
            envKey && envKey[0] != '\0') {
            const std::string key(envKey);
            const std::string url =
                "https://public-api.meteofrance.fr/public/DPObs/v1/station/"
                "infrahoraire-6m?format=json&apikey=" +
                key;
            std::string body;
            if (http_utils::httpGetCached(
                    url, (mfDir / "portail_6m.json").string(), kLiveTtlSeconds,
                    body, 15L)) {
                parseMeteoFrancePortailJson(body, out);
            }
        }

        // 2. Zero-auth Opendatasoft Météo-France SYNOP (60+ synoptic stations)
        const int64_t sinceSec = ((nowUtcSec() - 6 * 3600) / 900) * 900;
        const std::string sinceIso = formatUtcIso(sinceSec);
        const std::string odsUrl =
            "https://public.opendatasoft.com/api/explore/v2.1/catalog/"
            "datasets/donnees-synop-essentielles-omm/records?limit=100"
            "&order_by=date%20desc&where=date%3E%3D%27" +
            sinceIso + "%27";
        std::string odsBody;
        if (http_utils::httpGetCached(
                odsUrl, (mfDir / "ods_synop.json").string(), kLiveTtlSeconds,
                odsBody, 15L)) {
            std::vector<StationObs> odsObs;
            if (parseMeteoFranceOdsSynopJson(odsBody, odsObs)) {
                out.insert(out.end(), std::make_move_iterator(odsObs.begin()),
                           std::make_move_iterator(odsObs.end()));
            }
        }
        return !out.empty();
    }
};

// ============================================================================
// 14. Spain — AEMET OpenData Conventional Surface Network
//     Endpoint: https://opendata.aemet.es/opendata/api/observacion/convencional/todas
//     Activated when AEMET_API_KEY env var is set (two-step signed URL flow).
// ============================================================================
class AemetSpainProvider final : public IStationProvider {
  public:
    std::string name() const override { return "AEMET-ES"; }
    GeoBounds bounds() const override { return {27.5, 44.0, -18.5, 4.6}; }
    ProviderTier providerTier() const override {
        return ProviderTier::RegionalLazy;
    }
    QualityTier qualityTier() const override {
        return QualityTier::OfficialNMHS;
    }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::Wind | VarMask::Humidity |
               VarMask::Pressure;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        const char *envKey = std::getenv("AEMET_API_KEY");
        if (!envKey || envKey[0] == '\0') {
            return false;
        }

        const fs::path baseDir =
            cacheDir.empty() ? fs::path(".cache/data") : fs::path(cacheDir);
        const fs::path aemetDir = baseDir / "eu_extra" / "aemet";
        std::error_code ec;
        fs::create_directories(aemetDir, ec);

        const std::string obsCachePath =
            (aemetDir / "convencional_todas.json").string();

        // Reuse cached payload if fresh (< 15 min) without hitting step-1 API
        std::string dataBody;
        if (!http_utils::isBypassCache() && fs::exists(obsCachePath, ec)) {
            const auto ftime = fs::last_write_time(obsCachePath, ec);
            if (!ec) {
                const auto age =
                    std::chrono::duration_cast<std::chrono::seconds>(
                        fs::file_time_type::clock::now() - ftime)
                        .count();
                if (age >= 0 && age < kLiveTtlSeconds &&
                    http_utils::readFileString(obsCachePath, dataBody) &&
                    !dataBody.empty()) {
                    return parseAemetConventionalJson(dataBody, out);
                }
            }
        }

        // Step 1: Request signed data URL from AEMET OpenData
        const std::string metaUrl =
            "https://opendata.aemet.es/opendata/api/observacion/convencional/"
            "todas?api_key=" +
            std::string(envKey);
        std::string metaBody;
        if (!http_utils::httpGet(metaUrl, metaBody, 15L)) {
            // Fall back to stale cache if available
            if (http_utils::readFileString(obsCachePath, dataBody) &&
                !dataBody.empty()) {
                return parseAemetConventionalJson(dataBody, out);
            }
            return false;
        }

        mini_json::JsonValue metaRoot;
        if (!mini_json::parseJson(metaBody, metaRoot)) return false;
        const auto *datosNode = metaRoot.field("datos");
        if (!datosNode || !datosNode->isString() ||
            datosNode->asString().empty()) {
            return false;
        }

        // Step 2: Fetch actual JSON array of station observations
        if (!http_utils::httpGet(datosNode->asString(), dataBody, 20L)) {
            return false;
        }
        http_utils::writeFileStringAtomic(obsCachePath, dataBody);
        return parseAemetConventionalJson(dataBody, out);
    }
};

// ============================================================================
// 15. Spain (Catalunya) — Meteocat XEMA Open Data (Zero-auth Socrata API)
//     Metadata: https://analisi.transparenciacatalunya.cat/resource/yqwd-vj5e.json
//     Live obs: https://analisi.transparenciacatalunya.cat/resource/nzvn-apee.json
//     ~184 official stations (Temp, Wind, Solar GHI, RH, Pressure).
// ============================================================================
class CatalunyaXemaProvider final : public IStationProvider {
  public:
    std::string name() const override { return "Meteocat-XEMA"; }
    GeoBounds bounds() const override { return {40.4, 42.9, 0.1, 3.4}; }
    ProviderTier providerTier() const override {
        return ProviderTier::RegionalLazy;
    }
    QualityTier qualityTier() const override {
        return QualityTier::OfficialNMHS;
    }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::Wind | VarMask::SolarGhi |
               VarMask::Humidity | VarMask::Pressure;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        const fs::path baseDir =
            cacheDir.empty() ? fs::path(".cache/data") : fs::path(cacheDir);
        const fs::path xemaDir = baseDir / "eu_extra" / "meteocat_xema";
        std::error_code ec;
        fs::create_directories(xemaDir, ec);

        std::string metaBody;
        if (!http_utils::httpGetCached(
                "https://analisi.transparenciacatalunya.cat/resource/"
                "yqwd-vj5e.json?$limit=500",
                (xemaDir / "stations.json").string(), kMetadataTtlSeconds,
                metaBody, 15L)) {
            return false;
        }

        const int64_t sinceSec = ((nowUtcSec() - 2 * 3600) / 900) * 900;
        const std::string sinceIso = formatUtcIsoNoZ(sinceSec) + ".000";
        const std::string obsUrl =
            "https://analisi.transparenciacatalunya.cat/resource/"
            "nzvn-apee.json?$where=data_lectura%3E%3D%27" +
            sinceIso +
            "%27%20AND%20codi_variable%20in(%2730%27,%2731%27,%2732%27,%2733%"
            "27,%2734%27,%2736%27)&$order=data_lectura%20DESC&$limit=5000";
        std::string obsBody;
        if (!http_utils::httpGetCached(
                obsUrl, (xemaDir / "obs_latest.json").string(), kLiveTtlSeconds,
                obsBody, 20L)) {
            return false;
        }
        return parseCatalunyaXemaJson(metaBody, obsBody, out);
    }
};

} // namespace

bool parseMeteoFranceOdsSynopJson(const std::string &jsonBody,
                                  std::vector<StationObs> &out) {
    out.clear();
    mini_json::JsonValue root;
    if (!mini_json::parseJson(jsonBody, root)) return false;
    const auto *resultsNode = root.field("results");
    if (!resultsNode || !resultsNode->isArray()) return false;

    std::unordered_map<std::string, StationObs> byStation;
    for (const auto &rec : *resultsNode->asArray()) {
        if (!rec.isObject()) continue;
        const auto *idNode = rec.field("numer_sta");
        if (!idNode || !idNode->isString() || idNode->asString().empty()) {
            continue;
        }
        const std::string stId = idNode->asString();

        double lat = 0.0, lon = 0.0;
        const auto *coords = rec.field("coordonnees");
        if (!coords || !coords->isObject() ||
            !parseJsonDouble(coords->field("lat"), lat) ||
            !parseJsonDouble(coords->field("lon"), lon) ||
            !validLatLon(lat, lon)) {
            continue;
        }

        int64_t ts = nowUtcSec();
        if (const auto *dtNode = rec.field("date");
            dtNode && dtNode->isString()) {
            ts = parseTimestampUtc(dtNode->asString(), 0);
        }

        StationObs obs;
        obs.stationId = "MF_" + stId;
        obs.latDeg = lat;
        obs.lonDeg = lon;
        obs.timestampSec = ts;
        obs.qualityTier = QualityTier::OfficialNMHS;

        double alt = 0.0;
        if (parseJsonDouble(rec.field("altitude"), alt) && alt > -500.0 &&
            alt < 6000.0) {
            obs.elevationM = alt;
            obs.hasElevation = true;
        }

        double v = 0.0;
        if (parseJsonDouble(rec.field("tc"), v) && v >= -60.0 && v <= 60.0) {
            obs.tempC = v;
        } else if (parseJsonDouble(rec.field("t"), v) && v >= 210.0 &&
                   v <= 335.0) {
            obs.tempC = v - 273.15;
        }
        if (parseJsonDouble(rec.field("ff"), v) && v >= 0.0 && v <= 100.0) {
            obs.windSpeedMs = v;
        }
        if (parseJsonDouble(rec.field("dd"), v) && v >= 0.0 && v <= 360.0) {
            obs.windDirDeg = v;
        }
        if (parseJsonDouble(rec.field("u"), v) && v >= 0.0 && v <= 100.0) {
            obs.humidityPct = v;
        }
        if (parseJsonDouble(rec.field("pmer"), v) && v > 80000.0 &&
            v < 110000.0) {
            obs.pressureHpa = v / 100.0;
            obs.pressureRef = 1; // PressureRef::Mslp
        } else if (parseJsonDouble(rec.field("pres"), v) && v > 50000.0 &&
                   v < 110000.0) {
            obs.pressureHpa = v / 100.0;
            obs.pressureRef = 2; // PressureRef::Station
        }

        if (!obs.tempC.has_value() && !obs.windSpeedMs.has_value() &&
            !obs.humidityPct.has_value() && !obs.pressureHpa.has_value()) {
            continue;
        }

        auto it = byStation.find(obs.stationId);
        if (it == byStation.end() || ts > it->second.timestampSec) {
            byStation[obs.stationId] = std::move(obs);
        }
    }

    out.reserve(byStation.size());
    for (auto &[_, o] : byStation) out.push_back(std::move(o));
    return !out.empty();
}

bool parseMeteoFrancePortailJson(const std::string &jsonBody,
                                 std::vector<StationObs> &out) {
    out.clear();
    mini_json::JsonValue root;
    if (!mini_json::parseJson(jsonBody, root)) return false;
    const mini_json::JsonValue::Array *arr = root.asArray();
    if (!arr) {
        if (const auto *f = root.field("features"); f && f->isArray()) {
            arr = f->asArray();
        }
    }
    if (!arr) return false;

    std::unordered_map<std::string, StationObs> byStation;
    for (const auto &item : *arr) {
        if (!item.isObject()) continue;
        const mini_json::JsonValue *props = item.field("properties");
        const mini_json::JsonValue &obj =
            (props && props->isObject()) ? *props : item;

        std::string stId;
        if (const auto *n = obj.field("geo_id_insee"); n && n->isString()) {
            stId = n->asString();
        } else if (const auto *n = obj.field("id_station");
                   n && n->isString()) {
            stId = n->asString();
        }
        if (stId.empty()) continue;

        double lat = 0.0, lon = 0.0;
        if (!parseJsonDouble(obj.field("lat"), lat) ||
            !parseJsonDouble(obj.field("lon"), lon)) {
            if (const auto *geom = item.field("geometry")) {
                if (const auto *c = geom->field("coordinates");
                    c && c->isArray() && c->asArray()->size() >= 2) {
                    parseJsonDouble(&(*c->asArray())[0], lon);
                    parseJsonDouble(&(*c->asArray())[1], lat);
                }
            }
        }
        if (!validLatLon(lat, lon)) continue;

        int64_t ts = nowUtcSec();
        if (const auto *dt = obj.field("validity_time");
            dt && dt->isString()) {
            ts = parseTimestampUtc(dt->asString(), 0);
        }

        StationObs obs;
        obs.stationId = "MF6_" + stId;
        obs.latDeg = lat;
        obs.lonDeg = lon;
        obs.timestampSec = ts;
        obs.qualityTier = QualityTier::OfficialNMHS;

        double alt = 0.0;
        if (parseJsonDouble(obj.field("reference_height"), alt) &&
            alt > -500.0 && alt < 6000.0) {
            obs.elevationM = alt;
            obs.hasElevation = true;
        }

        double v = 0.0;
        if (parseJsonDouble(obj.field("t"), v)) {
            // portail-api reports Kelvin (~273.15)
            const double tc = (v > 150.0) ? (v - 273.15) : v;
            if (tc >= -60.0 && tc <= 60.0) obs.tempC = tc;
        }
        if (parseJsonDouble(obj.field("ff"), v) && v >= 0.0 && v <= 100.0) {
            obs.windSpeedMs = v;
        }
        if (parseJsonDouble(obj.field("dd"), v) && v >= 0.0 && v <= 360.0) {
            obs.windDirDeg = v;
        }
        if (parseJsonDouble(obj.field("u"), v) && v >= 0.0 && v <= 100.0) {
            obs.humidityPct = v;
        }
        if (parseJsonDouble(obj.field("pmer"), v) && v > 80000.0 &&
            v < 110000.0) {
            obs.pressureHpa = v / 100.0;
            obs.pressureRef = 1; // PressureRef::Mslp
        }
        if (!obs.tempC.has_value() && !obs.windSpeedMs.has_value() &&
            !obs.humidityPct.has_value() && !obs.pressureHpa.has_value()) {
            continue;
        }

        auto it = byStation.find(obs.stationId);
        if (it == byStation.end() || ts > it->second.timestampSec) {
            byStation[obs.stationId] = std::move(obs);
        }
    }

    out.reserve(byStation.size());
    for (auto &[_, o] : byStation) out.push_back(std::move(o));
    return !out.empty();
}

bool parseAemetConventionalJson(const std::string &jsonBody,
                                std::vector<StationObs> &out) {
    out.clear();
    // AEMET OpenData returns ISO-8859-1 (Latin-1) JSON; transcode any
    // non-UTF-8 high bytes to UTF-8 so strict mini_json accepts Spanish names.
    std::string utf8Body;
    utf8Body.reserve(jsonBody.size() + 64);
    const size_t len = jsonBody.size();
    for (size_t i = 0; i < len;) {
        const unsigned char c = static_cast<unsigned char>(jsonBody[i]);
        if (c < 0x80) {
            utf8Body.push_back(static_cast<char>(c));
            ++i;
        } else if ((c & 0xE0) == 0xC0 && i + 1 < len &&
                   (static_cast<unsigned char>(jsonBody[i + 1]) & 0xC0) == 0x80) {
            utf8Body.push_back(jsonBody[i]);
            utf8Body.push_back(jsonBody[i + 1]);
            i += 2;
        } else if ((c & 0xF0) == 0xE0 && i + 2 < len &&
                   (static_cast<unsigned char>(jsonBody[i + 1]) & 0xC0) == 0x80 &&
                   (static_cast<unsigned char>(jsonBody[i + 2]) & 0xC0) == 0x80) {
            utf8Body.push_back(jsonBody[i]);
            utf8Body.push_back(jsonBody[i + 1]);
            utf8Body.push_back(jsonBody[i + 2]);
            i += 3;
        } else {
            // Latin-1 byte -> 2-byte UTF-8
            utf8Body.push_back(static_cast<char>(0xC0 | (c >> 6)));
            utf8Body.push_back(static_cast<char>(0x80 | (c & 0x3F)));
            ++i;
        }
    }

    mini_json::JsonValue root;
    if (!mini_json::parseJson(utf8Body, root)) return false;
    const auto *arr = root.asArray();
    if (!arr) return false;

    std::unordered_map<std::string, StationObs> byStation;
    for (const auto &item : *arr) {
        if (!item.isObject()) continue;
        const auto *idNode = item.field("idema");
        if (!idNode || !idNode->isString() || idNode->asString().empty()) {
            continue;
        }
        double lat = 0.0, lon = 0.0;
        if (!parseJsonDouble(item.field("lat"), lat) ||
            !parseJsonDouble(item.field("lon"), lon) ||
            !validLatLon(lat, lon)) {
            continue;
        }

        int64_t ts = nowUtcSec();
        if (const auto *fint = item.field("fint"); fint && fint->isString()) {
            ts = parseTimestampUtc(fint->asString(), 0);
        }

        StationObs obs;
        obs.stationId = "AEMET_" + idNode->asString();
        obs.latDeg = lat;
        obs.lonDeg = lon;
        obs.timestampSec = ts;
        obs.qualityTier = QualityTier::OfficialNMHS;

        double alt = 0.0;
        if (parseJsonDouble(item.field("alt"), alt) && alt > -500.0 &&
            alt < 6000.0) {
            obs.elevationM = alt;
            obs.hasElevation = true;
        }

        double v = 0.0;
        if (parseJsonDouble(item.field("ta"), v) && v >= -50.0 && v <= 55.0) {
            obs.tempC = v;
        }
        if (parseJsonDouble(item.field("vv"), v) && v >= 0.0 && v <= 100.0) {
            obs.windSpeedMs = v;
        }
        if (parseJsonDouble(item.field("dv"), v) && v >= 0.0 && v <= 360.0) {
            obs.windDirDeg = v;
        }
        if (parseJsonDouble(item.field("hr"), v) && v >= 0.0 && v <= 100.0) {
            obs.humidityPct = v;
        }
        if (parseJsonDouble(item.field("pres_nmar"), v) && v >= 850.0 &&
            v <= 1100.0) {
            obs.pressureHpa = v;
            obs.pressureRef = 1; // PressureRef::Mslp
        } else if (parseJsonDouble(item.field("pres"), v) && v >= 600.0 &&
                   v <= 1100.0) {
            obs.pressureHpa = v;
            obs.pressureRef = 2; // PressureRef::Station
        }
        if (parseJsonDouble(item.field("prec"), v) && v >= 0.0 && v <= 300.0) {
            obs.precipMmH = v;
        }

        if (!obs.tempC.has_value() && !obs.windSpeedMs.has_value() &&
            !obs.precipMmH.has_value()) {
            continue;
        }

        auto it = byStation.find(obs.stationId);
        if (it == byStation.end() || ts > it->second.timestampSec) {
            byStation[obs.stationId] = std::move(obs);
        }
    }

    out.reserve(byStation.size());
    for (auto &[_, o] : byStation) out.push_back(std::move(o));
    return !out.empty();
}

bool parseCatalunyaXemaJson(const std::string &metaJson,
                            const std::string &obsJson,
                            std::vector<StationObs> &out) {
    out.clear();
    mini_json::JsonValue metaRoot, obsRoot;
    if (!mini_json::parseJson(metaJson, metaRoot) || !metaRoot.isArray()) {
        return false;
    }
    if (!mini_json::parseJson(obsJson, obsRoot) || !obsRoot.isArray()) {
        return false;
    }

    struct XemaMeta {
        double lat{0.0};
        double lon{0.0};
        double elevM{0.0};
        bool hasElev{false};
    };
    std::unordered_map<std::string, XemaMeta> metaByCode;
    for (const auto &s : *metaRoot.asArray()) {
        if (!s.isObject()) continue;
        const auto *codeNode = s.field("codi_estacio");
        if (!codeNode || !codeNode->isString() || codeNode->asString().empty()) {
            continue;
        }
        double lat = 0.0, lon = 0.0;
        if (!parseJsonDouble(s.field("latitud"), lat) ||
            !parseJsonDouble(s.field("longitud"), lon) ||
            !validLatLon(lat, lon)) {
            continue;
        }
        XemaMeta m;
        m.lat = lat;
        m.lon = lon;
        // XEMA Socrata metadata stores altitude in decimeters (e.g. 23160 =
        // 2316.0 m) and occasionally emits float-stringification artifacts
        // (>= 35000). Only accept plausible decimeter elevations in [-1000, 35000).
        double rawAlt = 0.0;
        if (parseJsonDouble(s.field("altitud"), rawAlt) && rawAlt >= -1000.0 &&
            rawAlt < 35000.0) {
            m.elevM = rawAlt / 10.0;
            m.hasElev = true;
        }
        metaByCode[codeNode->asString()] = m;
    }
    if (metaByCode.empty()) return false;

    struct XemaAccum {
        StationObs obs;
        int64_t tTs{0};
        int64_t wTs{0};
        int64_t wdTs{0};
        int64_t sTs{0};
        int64_t rhTs{0};
        int64_t pTs{0};
    };
    std::unordered_map<std::string, XemaAccum> accum;
    for (const auto &row : *obsRoot.asArray()) {
        if (!row.isObject()) continue;
        const auto *codeNode = row.field("codi_estacio");
        const auto *varNode = row.field("codi_variable");
        if (!codeNode || !codeNode->isString() || !varNode ||
            !varNode->isString()) {
            continue;
        }
        const auto mit = metaByCode.find(codeNode->asString());
        if (mit == metaByCode.end()) continue;

        double val = 0.0;
        if (!parseJsonDouble(row.field("valor_lectura"), val)) continue;

        int64_t ts = nowUtcSec();
        if (const auto *dt = row.field("data_lectura"); dt && dt->isString()) {
            ts = parseTimestampUtc(dt->asString(), 0);
        }

        auto &acc = accum[codeNode->asString()];
        if (acc.obs.stationId.empty()) {
            acc.obs.stationId = "XEMA_" + codeNode->asString();
            acc.obs.latDeg = mit->second.lat;
            acc.obs.lonDeg = mit->second.lon;
            acc.obs.elevationM = mit->second.elevM;
            acc.obs.hasElevation = mit->second.hasElev;
            acc.obs.qualityTier = QualityTier::OfficialNMHS;
        }
        if (ts > acc.obs.timestampSec) acc.obs.timestampSec = ts;

        const std::string &vc = varNode->asString();
        if (vc == "32" && val >= -45.0 && val <= 55.0 && ts >= acc.tTs) {
            acc.obs.tempC = val;
            acc.obs.tempTimestampSec = ts;
            acc.tTs = ts;
        } else if (vc == "30" && val >= 0.0 && val <= 100.0 && ts >= acc.wTs) {
            acc.obs.windSpeedMs = val;
            acc.obs.windTimestampSec = ts;
            acc.wTs = ts;
        } else if (vc == "31" && val >= 0.0 && val <= 360.0 && ts >= acc.wdTs) {
            acc.obs.windDirDeg = val;
            acc.wdTs = ts;
        } else if (vc == "33" && val >= 0.0 && val <= 100.0 && ts >= acc.rhTs) {
            acc.obs.humidityPct = val;
            acc.rhTs = ts;
        } else if (vc == "34" && val >= 600.0 && val <= 1100.0 &&
                   ts >= acc.pTs) {
            acc.obs.pressureHpa = val;
            acc.obs.pressureRef = 2; // PressureRef::Station
            acc.pTs = ts;
        } else if (vc == "36" && val >= 0.0 && val <= 1600.0 && ts >= acc.sTs) {
            acc.obs.solarWm2 = val;
            acc.obs.solarTimestampSec = ts;
            acc.sTs = ts;
        }
    }

    out.reserve(accum.size());
    for (auto &[_, acc] : accum) {
        if (acc.obs.tempC.has_value() || acc.obs.windSpeedMs.has_value() ||
            acc.obs.solarWm2.has_value() || acc.obs.humidityPct.has_value() ||
            acc.obs.pressureHpa.has_value()) {
            out.push_back(std::move(acc.obs));
        }
    }
    return !out.empty();
}

void registerExtraEuProviders(StationProviderPool &pool) {
    pool.addProvider(std::make_shared<ImgwPolandProvider>());
    pool.addProvider(std::make_shared<HungaroMetProvider>());
    pool.addProvider(std::make_shared<RomaniaAnmProvider>());
    pool.addProvider(std::make_shared<MeteoGaliciaProvider>());
    pool.addProvider(std::make_shared<CatalunyaXemaProvider>());
    pool.addProvider(std::make_shared<AemetSpainProvider>());
    pool.addProvider(std::make_shared<MeteoFranceSynopProvider>());
    pool.addProvider(std::make_shared<CroatiaDhmzProvider>());
    pool.addProvider(std::make_shared<IcelandImoProvider>());
    pool.addProvider(std::make_shared<IrelandMetEireannProvider>());
    pool.addProvider(std::make_shared<FinlandFmiProvider>());
    pool.addProvider(std::make_shared<BelgiumRmiProvider>());
    pool.addProvider(std::make_shared<AltoAdigeSiagProvider>());
    pool.addProvider(std::make_shared<LombardiaArpaProvider>());
    pool.addProvider(std::make_shared<TrentinoMeteoProvider>());
}
