#include "europe_providers.hpp"
#include "chelsa_baseline.hpp"
#include "humidity_baseline.hpp"
#include "pressure_baseline.hpp"

#include "http_utils.hpp"

#include "config_providers.hpp"
#include "eu_extra_providers.hpp"
#include "extra_100k_providers.hpp"
#include "ghcnh_dataset.hpp"
#include "global_extra_providers.hpp"
#include "iem_mega_providers.hpp"
#include "madis_provider.hpp"
#include "ocean_and_cwop_providers.hpp"
#include "solar_and_dense_providers.hpp"

#include <zlib.h>

#include <algorithm>
#include <atomic>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

namespace fs = std::filesystem;

namespace {

constexpr int kLiveTtlSeconds = 15 * 60;       // 15 minutes
constexpr int kMetadataTtlSeconds = 24 * 3600; // 24 hours
constexpr double kKnotsToMs = 0.514444;

bool httpGetRaw(const std::string &url, std::string &outBody,
                long timeoutSec = 20L, bool acceptGzip = true) {
    return http_utils::httpGet(url, outBody, timeoutSec, acceptGzip);
}

bool readFileString(const fs::path &path, std::string &out) {
    std::ifstream in(path, std::ios::binary | std::ios::ate);
    if (!in) return false;
    const auto sz = in.tellg();
    if (sz <= 0) return false;
    out.resize(static_cast<size_t>(sz));
    in.seekg(0, std::ios::beg);
    in.read(out.data(), sz);
    return static_cast<bool>(in);
}

bool writeFileStringAtomic(const fs::path &path, const std::string &data) {
    std::error_code ec;
    fs::create_directories(path.parent_path(), ec);
    if (ec) return false;

    static std::atomic<uint64_t> tmpSeq{0};
    const fs::path tmpPath =
        path.string() + ".tmp." +
        std::to_string(tmpSeq.fetch_add(1, std::memory_order_relaxed));

    {
        std::ofstream out(tmpPath, std::ios::binary | std::ios::trunc);
        if (!out) return false;
        if (!data.empty()) {
            out.write(data.data(), static_cast<std::streamsize>(data.size()));
        }
        out.flush();
        if (!out) {
            out.close();
            fs::remove(tmpPath, ec);
            return false;
        }
    }

    fs::rename(tmpPath, path, ec);
    if (ec) {
        fs::remove(tmpPath, ec);
        return false;
    }
    return true;
}

bool fetchCachedFile(const fs::path &cachePath, const std::string &url,
                     int ttlSeconds, std::string &outBody,
                     long timeoutSec = 20L, bool acceptGzip = true) {
    std::error_code ec;
    const bool exists = fs::is_regular_file(cachePath, ec) && !ec;
    if (exists && !http_utils::isBypassCache() && ttlSeconds > 0) {
        const auto mtime = fs::last_write_time(cachePath, ec);
        if (!ec) {
            const auto now = fs::file_time_type::clock::now();
            const auto ageSec =
                std::chrono::duration_cast<std::chrono::seconds>(now - mtime)
                    .count();
            if (ageSec >= 0 && ageSec < ttlSeconds) {
                if (readFileString(cachePath, outBody)) return true;
            }
        }
    }

    if (httpGetRaw(url, outBody, timeoutSec, acceptGzip)) {
        writeFileStringAtomic(cachePath, outBody);
        return true;
    }

    if (exists && readFileString(cachePath, outBody)) {
        return true;
    }
    return false;
}

bool gunzipBuffer(const std::string &compressed, std::string &outDecompressed) {
    if (compressed.size() < 2) return false;
    const auto b0 = static_cast<unsigned char>(compressed[0]);
    const auto b1 = static_cast<unsigned char>(compressed[1]);
    if (b0 != 0x1fu || b1 != 0x8bu) {
        outDecompressed = compressed;
        return true;
    }

    z_stream zs{};
    zs.next_in =
        reinterpret_cast<Bytef *>(const_cast<char *>(compressed.data()));
    zs.avail_in = static_cast<uInt>(compressed.size());
    if (inflateInit2(&zs, 16 + MAX_WBITS) != Z_OK) return false;

    outDecompressed.clear();
    outDecompressed.reserve(compressed.size() * 4);
    char chunk[65536];
    int ret = Z_OK;
    while (ret != Z_STREAM_END) {
        zs.next_out = reinterpret_cast<Bytef *>(chunk);
        zs.avail_out = static_cast<uInt>(sizeof(chunk));
        ret = inflate(&zs, Z_NO_FLUSH);
        if (ret != Z_OK && ret != Z_STREAM_END) {
            inflateEnd(&zs);
            return false;
        }
        outDecompressed.append(chunk, sizeof(chunk) - zs.avail_out);
        if (ret == Z_STREAM_END && zs.avail_in > 0) {
            if (inflateReset(&zs) != Z_OK) {
                inflateEnd(&zs);
                return false;
            }
            ret = Z_OK;
        }
    }
    inflateEnd(&zs);
    return !outDecompressed.empty();
}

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

bool parseDoubleStrict(const std::string &s, double &outVal) {
    const std::string t = trimCopy(s);
    if (t.empty() || t == "-" || t == "MM" || t == "M" || t == "T" ||
        t == "null" || t == "NaN" || t == "nan") {
        return false;
    }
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

void unixToUtcDate(int64_t unixSec, int &outY, int &outM, int &outD) {
    int64_t days = unixSec / 86400;
    if (unixSec < 0 && (unixSec % 86400) != 0) --days;
    civilFromDays(days, outY, outM, outD);
}

std::string formatUtcIsoMinute(int64_t unixSec) {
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
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%04d-%02d-%02dT%02d:%02d", y, mo, d, hh,
                  mm);
    return std::string(buf);
}

std::string formatUtcIsoSec(int64_t unixSec) {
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
    std::snprintf(buf, sizeof(buf), "%04d-%02d-%02dT%02d:%02d:%02d", y, mo, d,
                  hh, mm, ss);
    return std::string(buf);
}

bool parseIsoUtcTimestamp(const std::string &raw, int64_t &outSec) {
    const std::string s = trimCopy(raw);
    if (s.size() < 12) return false;
    int y = 0, mo = 0, d = 0, hh = 0, mm = 0, ss = 0;
    // Compact YYYYMMDDHHMM (MeteoSwiss VQHA80)
    if (s.size() == 12 &&
        std::all_of(s.begin(), s.end(),
                    [](char c) { return std::isdigit(static_cast<unsigned char>(c)) != 0; })) {
        if (std::sscanf(s.c_str(), "%4d%2d%2d%2d%2d", &y, &mo, &d, &hh, &mm) ==
            5) {
            if (mo >= 1 && mo <= 12 && d >= 1 && d <= 31 && hh >= 0 &&
                hh <= 23 && mm >= 0 && mm <= 59) {
                outSec = daysFromCivil(y, static_cast<unsigned>(mo),
                                       static_cast<unsigned>(d)) *
                             86400 +
                         static_cast<int64_t>(hh) * 3600 +
                         static_cast<int64_t>(mm) * 60;
                return true;
            }
        }
        return false;
    }

    const int matched =
        std::sscanf(s.c_str(), "%d-%d-%d%*1[T ]%d:%d:%d", &y, &mo, &d, &hh,
                    &mm, &ss);
    if (matched < 5) return false;
    if (mo < 1 || mo > 12 || d < 1 || d > 31 || hh < 0 || hh > 23 || mm < 0 ||
        mm > 59 || ss < 0 || ss > 60) {
        return false;
    }
    outSec = daysFromCivil(y, static_cast<unsigned>(mo),
                           static_cast<unsigned>(d)) *
                 86400 +
             static_cast<int64_t>(hh) * 3600 + static_cast<int64_t>(mm) * 60 +
             static_cast<int64_t>(ss);
    return true;
}

// Parses ARSO "DD.MM.YYYY HH:MM UTC"
bool parseArsoUtcTimestamp(const std::string &raw, int64_t &outSec) {
    int d = 0, mo = 0, y = 0, hh = 0, mm = 0;
    if (std::sscanf(raw.c_str(), "%d.%d.%d %d:%d", &d, &mo, &y, &hh, &mm) !=
        5) {
        return false;
    }
    if (mo < 1 || mo > 12 || d < 1 || d > 31 || hh < 0 || hh > 23 || mm < 0 ||
        mm > 59) {
        return false;
    }
    outSec = daysFromCivil(y, static_cast<unsigned>(mo),
                           static_cast<unsigned>(d)) *
                 86400 +
             static_cast<int64_t>(hh) * 3600 + static_cast<int64_t>(mm) * 60;
    return true;
}

void splitDelimitedLine(const std::string &line, char delim,
                        std::vector<std::string> &outCols) {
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
            } else if (c == delim) {
                outCols.push_back(std::move(field));
                field.clear();
            } else if (c != '\r') {
                field.push_back(c);
            }
        }
    }
    outCols.push_back(std::move(field));
}

size_t findMatchingBracket(const std::string &s, size_t openPos, char openCh,
                           char closeCh) {
    int depth = 0;
    bool inStr = false;
    for (size_t i = openPos; i < s.size(); ++i) {
        const char c = s[i];
        if (inStr) {
            if (c == '\\') {
                ++i;
            } else if (c == '"') {
                inStr = false;
            }
        } else {
            if (c == '"') {
                inStr = true;
            } else if (c == openCh) {
                ++depth;
            } else if (c == closeCh) {
                --depth;
                if (depth == 0) return i;
            }
        }
    }
    return std::string::npos;
}

bool extractJsonString(const std::string &obj, const std::string &key,
                       std::string &outVal, size_t startPos = 0) {
    const std::string pat = "\"" + key + "\"";
    size_t pos = obj.find(pat, startPos);
    if (pos == std::string::npos) return false;
    pos = obj.find(':', pos + pat.size());
    if (pos == std::string::npos) return false;
    ++pos;
    while (pos < obj.size() &&
           std::isspace(static_cast<unsigned char>(obj[pos]))) {
        ++pos;
    }
    if (pos >= obj.size() || obj[pos] != '"') return false;
    ++pos;
    std::string val;
    while (pos < obj.size()) {
        const char c = obj[pos++];
        if (c == '\\' && pos < obj.size()) {
            val.push_back(obj[pos++]);
        } else if (c == '"') {
            outVal = std::move(val);
            return true;
        } else {
            val.push_back(c);
        }
    }
    return false;
}

bool extractJsonNumber(const std::string &obj, const std::string &key,
                       double &outVal, size_t startPos = 0) {
    const std::string pat = "\"" + key + "\"";
    size_t pos = obj.find(pat, startPos);
    if (pos == std::string::npos) return false;
    pos = obj.find(':', pos + pat.size());
    if (pos == std::string::npos) return false;
    ++pos;
    while (pos < obj.size() &&
           std::isspace(static_cast<unsigned char>(obj[pos]))) {
        ++pos;
    }
    if (pos >= obj.size()) return false;
    char *endPtr = nullptr;
    const double v = std::strtod(obj.c_str() + pos, &endPtr);
    if (endPtr == obj.c_str() + pos || !std::isfinite(v)) return false;
    outVal = v;
    return true;
}

bool extractJsonBool(const std::string &obj, const std::string &key,
                     bool &outVal, size_t startPos = 0) {
    const std::string pat = "\"" + key + "\"";
    size_t pos = obj.find(pat, startPos);
    if (pos == std::string::npos) return false;
    pos = obj.find(':', pos + pat.size());
    if (pos == std::string::npos) return false;
    ++pos;
    while (pos < obj.size() &&
           std::isspace(static_cast<unsigned char>(obj[pos]))) {
        ++pos;
    }
    if (obj.compare(pos, 4, "true") == 0) {
        outVal = true;
        return true;
    }
    if (obj.compare(pos, 5, "false") == 0) {
        outVal = false;
        return true;
    }
    return false;
}

void parseStringArray(const std::string &json, size_t arrStart, size_t arrEnd,
                      std::vector<std::string> &out) {
    out.clear();
    size_t pos = arrStart + 1;
    while (pos < arrEnd) {
        const size_t q1 = json.find('"', pos);
        if (q1 == std::string::npos || q1 >= arrEnd) break;
        const size_t q2 = json.find('"', q1 + 1);
        if (q2 == std::string::npos || q2 > arrEnd) break;
        out.push_back(json.substr(q1 + 1, q2 - q1 - 1));
        pos = q2 + 1;
    }
}

void parseNullableDoubleArray(const std::string &json, size_t arrStart,
                              size_t arrEnd, std::vector<double> &out,
                              std::vector<bool> &valid) {
    out.clear();
    valid.clear();
    size_t pos = arrStart + 1;
    while (pos < arrEnd) {
        while (pos < arrEnd &&
               (std::isspace(static_cast<unsigned char>(json[pos])) ||
                json[pos] == ',')) {
            ++pos;
        }
        if (pos >= arrEnd) break;
        size_t tokEnd = pos;
        while (tokEnd < arrEnd && json[tokEnd] != ',' && json[tokEnd] != ']') {
            ++tokEnd;
        }
        double v = 0.0;
        const bool ok = parseDoubleStrict(json.substr(pos, tokEnd - pos), v);
        out.push_back(ok ? v : 0.0);
        valid.push_back(ok);
        pos = tokEnd + 1;
    }
}

bool extractXmlTag(const std::string &block, const std::string &tag,
                   std::string &outVal) {
    const std::string open = "<" + tag + ">";
    const std::string close = "</" + tag + ">";
    const size_t p0 = block.find(open);
    if (p0 == std::string::npos) return false;
    const size_t p1 = block.find(close, p0 + open.size());
    if (p1 == std::string::npos) return false;
    outVal = trimCopy(block.substr(p0 + open.size(), p1 - (p0 + open.size())));
    return !outVal.empty();
}

// ============================================================================
// 1. Global Backbone: METAR (Temp + Wind + Pressure) + IEM History
// ============================================================================
class MetarProvider : public IStationProvider {
  public:
    std::string name() const override { return "METAR"; }
    GeoBounds bounds() const override { return {-90.0, 90.0, -180.0, 180.0}; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::Wind | VarMask::Pressure |
               VarMask::Humidity | VarMask::Precip;
    }
    bool isGlobal() const override { return true; }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        const fs::path baseDir =
            cacheDir.empty() ? fs::path(".cache/data") : fs::path(cacheDir);
        const fs::path cachePath = baseDir / "metar" / "metars.cache.csv.gz";

        std::string rawBytes;
        if (!fetchCachedFile(
                cachePath,
                "https://aviationweather.gov/data/cache/metars.cache.csv.gz",
                kLiveTtlSeconds, rawBytes, 25L, false)) {
            return false;
        }

        std::string csvText;
        if (!gunzipBuffer(rawBytes, csvText)) return false;

        int idxStn = -1, idxLat = -1, idxLon = -1, idxElev = -1, idxTemp = -1,
            idxDewp = -1, idxTime = -1, idxWspd = -1, idxWdir = -1, idxSlp = -1,
            idxAlti = -1, idxPrecip = -1;
        bool headerFound = false;

        std::unordered_map<std::string, StationObs> latest;
        latest.reserve(6000);
        std::vector<std::string> cols;
        cols.reserve(48);

        size_t pos = 0;
        const size_t n = csvText.size();
        while (pos < n) {
            size_t eol = csvText.find('\n', pos);
            if (eol == std::string::npos) eol = n;
            const std::string line = csvText.substr(pos, eol - pos);
            pos = (eol < n) ? (eol + 1) : n;
            if (line.empty()) continue;

            splitDelimitedLine(line, ',', cols);
            if (!headerFound) {
                for (size_t i = 0; i < cols.size(); ++i) {
                    const std::string k = toLowerCopy(trimCopy(cols[i]));
                    if (k == "station_id") idxStn = static_cast<int>(i);
                    else if (k == "latitude") idxLat = static_cast<int>(i);
                    else if (k == "longitude") idxLon = static_cast<int>(i);
                    else if (k == "elevation_m") idxElev = static_cast<int>(i);
                    else if (k == "temp_c") idxTemp = static_cast<int>(i);
                    else if (k == "dewpoint_c") idxDewp = static_cast<int>(i);
                    else if (k == "observation_time")
                        idxTime = static_cast<int>(i);
                    else if (k == "wind_speed_kt")
                        idxWspd = static_cast<int>(i);
                    else if (k == "wind_dir_degrees")
                        idxWdir = static_cast<int>(i);
                    else if (k == "sea_level_pressure_mb")
                        idxSlp = static_cast<int>(i);
                    else if (k == "altim_in_hg")
                        idxAlti = static_cast<int>(i);
                    else if (k == "precip_in")
                        idxPrecip = static_cast<int>(i);
                }
                if (idxStn >= 0 && idxLat >= 0 && idxLon >= 0) {
                    headerFound = true;
                }
                continue;
            }

            const int maxReq = std::max({idxStn, idxLat, idxLon});
            if (static_cast<int>(cols.size()) <= maxReq) continue;

            const std::string stn = trimCopy(cols[idxStn]);
            if (stn.empty()) continue;

            double lat = 0.0, lon = 0.0;
            if (!parseDoubleStrict(cols[idxLat], lat) ||
                !parseDoubleStrict(cols[idxLon], lon)) {
                continue;
            }
            if (lat < -90.0 || lat > 90.0 || lon < -180.0 || lon > 180.0) {
                continue;
            }

            StationObs obs;
            obs.stationId = stn;
            obs.latDeg = lat;
            obs.lonDeg = lon;
            if (idxElev >= 0 && static_cast<int>(cols.size()) > idxElev) {
                if (parseDoubleStrict(cols[idxElev], obs.elevationM)) {
                    obs.hasElevation = true;
                }
            }
            if (idxTime >= 0 && static_cast<int>(cols.size()) > idxTime) {
                parseIsoUtcTimestamp(cols[idxTime], obs.timestampSec);
            }
            if (idxTemp >= 0 && static_cast<int>(cols.size()) > idxTemp) {
                double tc = 0.0;
                if (parseDoubleStrict(cols[idxTemp], tc) && tc >= -100.0 &&
                    tc <= 70.0) {
                    obs.tempC = tc;
                }
            }
            if (idxDewp >= 0 && static_cast<int>(cols.size()) > idxDewp) {
                double td = 0.0;
                if (parseDoubleStrict(cols[idxDewp], td) && td >= -100.0 &&
                    td <= 60.0) {
                    obs.dewPointC = td;
                }
            }
            if (obs.tempC.has_value() && obs.dewPointC.has_value() &&
                *obs.dewPointC <= *obs.tempC + 0.5) {
                obs.humidityPct = HumidityBaseline::rhFromTempDewPoint(
                    *obs.tempC, std::min(*obs.dewPointC, *obs.tempC));
            }
            if (idxWspd >= 0 && static_cast<int>(cols.size()) > idxWspd) {
                double kt = 0.0;
                if (parseDoubleStrict(cols[idxWspd], kt) && kt >= 0.0 &&
                    kt <= 200.0) {
                    obs.windSpeedMs = kt * kKnotsToMs;
                }
            }
            if (idxWdir >= 0 && static_cast<int>(cols.size()) > idxWdir) {
                double wd = 0.0;
                if (parseDoubleStrict(cols[idxWdir], wd) && wd >= 0.0 &&
                    wd <= 360.0) {
                    obs.windDirDeg = wd;
                }
            }
            if (idxSlp >= 0 && static_cast<int>(cols.size()) > idxSlp) {
                double p = 0.0;
                if (parseDoubleStrict(cols[idxSlp], p) && p >= 850.0 &&
                    p <= 1100.0) {
                    obs.pressureHpa = p;
                    obs.pressureRef = 1; // PressureRef::Mslp
                }
            }
            if (!obs.pressureHpa.has_value() && idxAlti >= 0 &&
                static_cast<int>(cols.size()) > idxAlti) {
                double alti = 0.0;
                if (parseDoubleStrict(cols[idxAlti], alti) && alti >= 25.0 &&
                    alti <= 32.5) {
                    obs.pressureHpa = alti * 33.8638866667;
                    obs.pressureRef = 3; // PressureRef::AltimeterQnh
                }
            }
            if (idxPrecip >= 0 && static_cast<int>(cols.size()) > idxPrecip) {
                double pin = 0.0;
                if (parseDoubleStrict(cols[idxPrecip], pin) && pin >= 0.0 &&
                    pin * 25.4 <= 500.0) {
                    obs.precipMmH = pin * 25.4;
                }
            }

            if (!obs.tempC.has_value() && !obs.windSpeedMs.has_value() &&
                !obs.pressureHpa.has_value() && !obs.precipMmH.has_value()) {
                continue;
            }

            auto it = latest.find(stn);
            if (it == latest.end() ||
                obs.timestampSec >= it->second.timestampSec) {
                latest[stn] = std::move(obs);
            }
        }

        out.reserve(latest.size());
        for (auto &kv : latest) out.push_back(std::move(kv.second));
        return !out.empty();
    }

    bool supportsHistory(WeatherVar var) const override {
        return var != WeatherVar::SolarGhi;
    }

    bool fetchHistory(const std::vector<std::string> &stationIds,
                      WeatherVar var, int64_t startUtc, int64_t endUtc,
                      const std::string &cacheDir, std::vector<DataPoint> &out,
                      std::function<void(float)> progressCb) override {
        out.clear();
        if (var == WeatherVar::SolarGhi) return false;
        if (var == WeatherVar::Temperature) {
            MetarTempDataset helper;
            return helper.fetchStationHistory(stationIds, startUtc, endUtc,
                                              cacheDir, out,
                                              std::move(progressCb));
        }

        // Map remaining variables to IEM ASOS history parameters
        const char *iemParam = nullptr;
        const char *iemSubdir = nullptr;
        double scale = 1.0;
        double minVal = -1e9, maxVal = 1e9;
        switch (var) {
        case WeatherVar::WindSpeed:
            iemParam = "sknt";
            iemSubdir = "iem_wind";
            scale = kKnotsToMs;
            minVal = 0.0;
            maxVal = 100.0;
            break;
        case WeatherVar::Pressure:
            iemParam = "mslp,alti";
            iemSubdir = "iem_pres";
            scale = 1.0;
            minVal = 850.0;
            maxVal = 1085.0;
            break;
        case WeatherVar::Humidity:
            iemParam = "dwpc";
            iemSubdir = "iem_dwpc";
            scale = 1.0;
            minVal = -90.0;
            maxVal = 45.0;
            break;
        case WeatherVar::Precip:
            iemParam = "p01m";
            iemSubdir = "iem_p01m";
            scale = 1.0;
            minVal = 0.0;
            maxVal = 500.0;
            break;
        default:
            return false;
        }

        if (stationIds.empty() || endUtc < startUtc) return false;
        const fs::path baseDir =
            cacheDir.empty() ? fs::path(".cache/data") : fs::path(cacheDir);
        const fs::path iemDir = baseDir / iemSubdir;

        int y1 = 0, m1 = 0, d1 = 0, y2 = 0, m2 = 0, d2 = 0;
        unixToUtcDate(startUtc, y1, m1, d1);
        unixToUtcDate(endUtc + 86400, y2, m2, d2);

        const int64_t nowSec =
            std::chrono::duration_cast<std::chrono::seconds>(
                std::chrono::system_clock::now().time_since_epoch())
                .count();
        const int ttl = (endUtc < nowSec - 86400) ? (7 * 86400) : (15 * 60);

        for (size_t i = 0; i < stationIds.size(); ++i) {
            const std::string id = trimCopy(stationIds[i]);
            if (!id.empty()) {
                char urlBuf[512];
                std::snprintf(
                    urlBuf, sizeof(urlBuf),
                    "https://mesonet.agron.iastate.edu/cgi-bin/request/asos.py"
                    "?station=%s&data=%s&year1=%d&month1=%d&day1=%d"
                    "&year2=%d&month2=%d&day2=%d&tz=Etc%%2FUTC&format=onlycomma"
                    "&latlon=yes&elev=yes&missing=empty&trace=empty&direct=no"
                    "&report_type=3&report_type=4",
                    id.c_str(), iemParam, y1, m1, d1, y2, m2, d2);
                char tag[64];
                std::snprintf(tag, sizeof(tag), "%04d%02d%02d_%04d%02d%02d",
                              y1, m1, d1, y2, m2, d2);
                std::string body;
                if (fetchCachedFile(iemDir / (id + "_" + tag + ".csv"), urlBuf,
                                    ttl, body, 25L)) {
                    size_t pos = 0;
                    int idxValid = -1, idxLat = -1, idxLon = -1, idxElev = -1,
                        idxVal = -1, idxAltVal = -1;
                    bool hdr = false;
                    std::vector<std::string> cols;
                    while (pos < body.size()) {
                        size_t eol = body.find('\n', pos);
                        if (eol == std::string::npos) eol = body.size();
                        const std::string line = body.substr(pos, eol - pos);
                        pos = (eol < body.size()) ? (eol + 1) : body.size();
                        if (line.empty() || line[0] == '#') continue;
                        splitDelimitedLine(line, ',', cols);
                        if (!hdr) {
                            for (size_t c = 0; c < cols.size(); ++c) {
                                const std::string k =
                                    toLowerCopy(trimCopy(cols[c]));
                                if (k == "valid") idxValid = static_cast<int>(c);
                                else if (k == "lat") idxLat = static_cast<int>(c);
                                else if (k == "lon") idxLon = static_cast<int>(c);
                                else if (k == "elevation")
                                    idxElev = static_cast<int>(c);
                                else if (var == WeatherVar::Pressure &&
                                         k == "mslp")
                                    idxVal = static_cast<int>(c);
                                else if (var == WeatherVar::Pressure &&
                                         k == "alti")
                                    idxAltVal = static_cast<int>(c);
                                else if (k == iemParam)
                                    idxVal = static_cast<int>(c);
                            }
                            if (idxValid >= 0 &&
                                (idxVal >= 0 || idxAltVal >= 0)) {
                                hdr = true;
                            }
                            continue;
                        }
                        if (static_cast<int>(cols.size()) <= idxValid) {
                            continue;
                        }
                        int64_t ts = 0;
                        if (!parseIsoUtcTimestamp(cols[idxValid], ts)) continue;
                        if (ts < startUtc || ts > endUtc) continue;
                        double val = 0.0;
                        bool hasVal = false;
                        if (idxVal >= 0 &&
                            static_cast<int>(cols.size()) > idxVal) {
                            double rawV = 0.0;
                            if (parseDoubleStrict(cols[idxVal], rawV)) {
                                val = rawV * scale;
                                hasVal = true;
                            }
                        }
                        if (!hasVal && var == WeatherVar::Pressure &&
                            idxAltVal >= 0 &&
                            static_cast<int>(cols.size()) > idxAltVal) {
                            double alti = 0.0;
                            if (parseDoubleStrict(cols[idxAltVal], alti) &&
                                alti >= 25.0 && alti <= 32.5) {
                                val = alti * 33.8638866667;
                                hasVal = true;
                            }
                        }
                        if (!hasVal || val < minVal || val > maxVal) continue;
                        DataPoint dp;
                        dp.stationId = id;
                        if (idxLat >= 0 &&
                            static_cast<int>(cols.size()) > idxLat) {
                            parseDoubleStrict(cols[idxLat], dp.latDeg);
                        }
                        if (idxLon >= 0 &&
                            static_cast<int>(cols.size()) > idxLon) {
                            parseDoubleStrict(cols[idxLon], dp.lonDeg);
                        }
                        if (idxElev >= 0 &&
                            static_cast<int>(cols.size()) > idxElev) {
                            parseDoubleStrict(cols[idxElev], dp.elevationM);
                        }
                        dp.value = val;
                        dp.timestampSec = ts;
                        out.push_back(std::move(dp));
                    }
                }
            }
            if (progressCb) {
                progressCb(static_cast<float>(i + 1) /
                           static_cast<float>(stationIds.size()));
            }
        }
        return !out.empty();
    }
};

// ============================================================================
// 2. Global Backbone: NOAA NDBC (Marine Temp + Wind + Pressure)
// ============================================================================
class NoaaNdbcProvider : public IStationProvider {
  public:
    std::string name() const override { return "NDBC"; }
    GeoBounds bounds() const override { return {-90.0, 90.0, -180.0, 180.0}; }
    bool isGlobal() const override { return true; }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        const fs::path baseDir =
            cacheDir.empty() ? fs::path(".cache/data") : fs::path(cacheDir);
        std::string body;
        if (!fetchCachedFile(baseDir / "synop" / "ndbc_latest_obs.txt",
                             "https://www.ndbc.noaa.gov/data/latest_obs/"
                             "latest_obs.txt",
                             kLiveTtlSeconds, body, 20L)) {
            return false;
        }

        int idxStn = 0, idxLat = 1, idxLon = 2, idxYr = 3, idxMo = 4,
            idxDy = 5, idxHr = 6, idxMn = 7, idxWdir = 8, idxWspd = 9,
            idxPres = 15, idxAtmp = 17;
        bool hdrParsed = false;

        std::istringstream iss(body);
        std::string line;
        while (std::getline(iss, line)) {
            if (line.empty()) continue;
            if (line[0] == '#') {
                if (!hdrParsed && line.find("STN") != std::string::npos) {
                    std::istringstream hss(line.substr(1));
                    std::string tok;
                    int col = 0;
                    while (hss >> tok) {
                        if (tok == "STN") idxStn = col;
                        else if (tok == "LAT") idxLat = col;
                        else if (tok == "LON") idxLon = col;
                        else if (tok == "YYYY") idxYr = col;
                        else if (tok == "MM") idxMo = col;
                        else if (tok == "DD") idxDy = col;
                        else if (tok == "hh") idxHr = col;
                        else if (tok == "mm") idxMn = col;
                        else if (tok == "WDIR") idxWdir = col;
                        else if (tok == "WSPD") idxWspd = col;
                        else if (tok == "PRES") idxPres = col;
                        else if (tok == "ATMP") idxAtmp = col;
                        ++col;
                    }
                    hdrParsed = true;
                }
                continue;
            }

            std::istringstream lss(line);
            std::vector<std::string> toks;
            std::string tok;
            while (lss >> tok) toks.push_back(std::move(tok));
            if (static_cast<int>(toks.size()) <=
                std::max({idxStn, idxLat, idxLon, idxMn})) {
                continue;
            }

            double lat = 0.0, lon = 0.0;
            if (!parseDoubleStrict(toks[idxLat], lat) ||
                !parseDoubleStrict(toks[idxLon], lon)) {
                continue;
            }

            StationObs obs;
            obs.stationId = "NDBC_" + toks[idxStn];
            obs.latDeg = lat;
            obs.lonDeg = lon;
            obs.elevationM = 0.0;

            const int yr = std::atoi(toks[idxYr].c_str());
            const int mo = std::atoi(toks[idxMo].c_str());
            const int dy = std::atoi(toks[idxDy].c_str());
            const int hr = std::atoi(toks[idxHr].c_str());
            const int mn = std::atoi(toks[idxMn].c_str());
            if (yr >= 2000 && mo >= 1 && mo <= 12 && dy >= 1 && dy <= 31 &&
                hr >= 0 && hr <= 23 && mn >= 0 && mn <= 59) {
                obs.timestampSec =
                    daysFromCivil(yr, static_cast<unsigned>(mo),
                                  static_cast<unsigned>(dy)) *
                        86400 +
                    static_cast<int64_t>(hr) * 3600 +
                    static_cast<int64_t>(mn) * 60;
            }

            if (static_cast<int>(toks.size()) > idxAtmp) {
                double tc = 0.0;
                if (parseDoubleStrict(toks[idxAtmp], tc) && tc >= -100.0 &&
                    tc <= 70.0) {
                    obs.tempC = tc;
                }
            }
            if (static_cast<int>(toks.size()) > idxWspd) {
                double ws = 0.0;
                if (parseDoubleStrict(toks[idxWspd], ws) && ws >= 0.0 &&
                    ws <= 100.0) {
                    obs.windSpeedMs = ws;
                }
            }
            if (static_cast<int>(toks.size()) > idxWdir) {
                double wd = 0.0;
                if (parseDoubleStrict(toks[idxWdir], wd) && wd >= 0.0 &&
                    wd <= 360.0) {
                    obs.windDirDeg = wd;
                }
            }
            if (static_cast<int>(toks.size()) > idxPres) {
                double p = 0.0;
                if (parseDoubleStrict(toks[idxPres], p) && p >= 850.0 &&
                    p <= 1100.0) {
                    obs.pressureHpa = p;
                }
            }

            if (obs.tempC.has_value() || obs.windSpeedMs.has_value()) {
                out.push_back(std::move(obs));
            }
        }
        return !out.empty();
    }
};

// ============================================================================
// 3. Global Backbone: NOAA NCEI GHCNh (Viewport-gated + Full History)
// ============================================================================
class NoaaGhcnhProvider : public IStationProvider {
  public:
    std::string name() const override { return "GHCNh"; }
    GeoBounds bounds() const override { return {-90.0, 90.0, -180.0, 180.0}; }
    bool isGlobal() const override { return true; }
    FetchMode fetchMode() const override { return FetchMode::StationCatalog; }
    // NCEI GHCNh PSV files lag real-time by 1-3 days; align with fetchViewportGrid.
    int64_t maxObsAgeSec() const override { return 4 * 86400; }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        // Fast catalog index only; live tails are fetched per viewport
        return ghcnh_.fetchOrUpdate(cacheDir);
    }

    bool fetchViewport(const GeoBounds &vp, const std::string &cacheDir,
                       std::vector<StationObs> &out) override {
        out.clear();
        std::vector<DataPoint> pts;
        if (!ghcnh_.fetchViewportGrid(vp.minLat, vp.maxLat, vp.minLon,
                                      vp.maxLon, cacheDir, pts)) {
            return false;
        }
        out.reserve(pts.size());
        for (auto &dp : pts) {
            StationObs obs;
            obs.stationId = std::move(dp.stationId);
            obs.latDeg = dp.latDeg;
            obs.lonDeg = dp.lonDeg;
            obs.elevationM = dp.elevationM;
            obs.hasElevation = std::isfinite(dp.elevationM);
            obs.timestampSec = dp.timestampSec;
            obs.tempC = dp.value;
            out.push_back(std::move(obs));
        }
        return !out.empty();
    }

    bool supportsHistory(WeatherVar var) const override {
        return var == WeatherVar::Temperature;
    }

    bool fetchHistory(const std::vector<std::string> &stationIds,
                      WeatherVar var, int64_t startUtc, int64_t endUtc,
                      const std::string &cacheDir, std::vector<DataPoint> &out,
                      std::function<void(float)> progressCb) override {
        if (var != WeatherVar::Temperature) return false;
        return ghcnh_.fetchStationHistory(stationIds, startUtc, endUtc,
                                          cacheDir, out,
                                          std::move(progressCb));
    }

  private:
    NoaaGhcnhDataset ghcnh_;
};

// ============================================================================
// 4. Austria — GeoSphere TAWES (Temp TL, Wind FF/DD, Solar GLOW + History)
// ============================================================================
class GeoSphereTawesProvider : public IStationProvider {
  public:
    std::string name() const override { return "TAWES"; }
    GeoBounds bounds() const override { return {46.2, 49.2, 9.3, 17.3}; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::SolarGhi | VarMask::Wind |
               VarMask::Humidity | VarMask::Pressure | VarMask::Precip;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        const fs::path baseDir =
            cacheDir.empty() ? fs::path(".cache/data") : fs::path(cacheDir);
        const fs::path dir = baseDir / "europe" / "tawes";

        std::unordered_map<std::string, Meta> meta;
        if (!loadMeta(dir, meta)) return false;

        std::vector<std::string> ids;
        ids.reserve(meta.size());
        for (const auto &kv : meta) ids.push_back(kv.first);
        std::sort(ids.begin(), ids.end());

        constexpr size_t kBatch = 100;
        size_t batchIdx = 0;
        for (size_t s = 0; s < ids.size(); s += kBatch, ++batchIdx) {
            const size_t e = std::min(s + kBatch, ids.size());
            std::string list;
            for (size_t i = s; i < e; ++i) {
                if (i > s) list.push_back(',');
                list += ids[i];
            }

            const std::string url =
                "https://dataset.api.hub.geosphere.at/v1/station/current/"
                "tawes-v1-10min?parameters=TL,FF,DD,GLOW,RF,P,RR&station_ids=" +
                list;
            std::string body;
            if (!fetchCachedFile(
                    dir / ("tawes_multi_" + std::to_string(batchIdx) + ".json"),
                    url, kLiveTtlSeconds, body, 15L)) {
                continue;
            }

            std::vector<int64_t> batchTs;
            if (const size_t tsPos = body.find("\"timestamps\"");
                tsPos != std::string::npos) {
                const size_t a0 = body.find('[', tsPos);
                const size_t a1 = (a0 != std::string::npos)
                                      ? findMatchingBracket(body, a0, '[', ']')
                                      : std::string::npos;
                if (a0 != std::string::npos && a1 != std::string::npos) {
                    std::vector<std::string> tsStrs;
                    parseStringArray(body, a0, a1, tsStrs);
                    for (const auto &ts : tsStrs) {
                        int64_t sec = 0;
                        parseIsoUtcTimestamp(ts, sec);
                        batchTs.push_back(sec);
                    }
                }
            }

            const size_t featKey = body.find("\"features\"");
            if (featKey == std::string::npos) continue;
            const size_t arrStart = body.find('[', featKey);
            if (arrStart == std::string::npos) continue;
            const size_t arrEnd = findMatchingBracket(body, arrStart, '[', ']');
            if (arrEnd == std::string::npos) continue;

            size_t pos = arrStart + 1;
            while (pos < arrEnd) {
                const size_t f0 = body.find('{', pos);
                if (f0 == std::string::npos || f0 >= arrEnd) break;
                const size_t f1 = findMatchingBracket(body, f0, '{', '}');
                if (f1 == std::string::npos || f1 > arrEnd) break;
                const std::string feat = body.substr(f0, f1 - f0 + 1);
                pos = f1 + 1;

                std::string stId;
                if (!extractJsonString(feat, "station", stId)) continue;
                const auto mit = meta.find(stId);
                if (mit == meta.end()) continue;

                auto extractLatestParam = [&](const char *param,
                                              int64_t &tsOut) -> std::optional<double> {
                    const std::string pKey = std::string("\"") + param + "\"";
                    const size_t pk = feat.find(pKey);
                    if (pk == std::string::npos) return std::nullopt;
                    const size_t dk = feat.find("\"data\"", pk);
                    if (dk == std::string::npos) return std::nullopt;
                    const size_t a0 = feat.find('[', dk);
                    const size_t a1 =
                        (a0 != std::string::npos)
                            ? findMatchingBracket(feat, a0, '[', ']')
                            : std::string::npos;
                    if (a0 == std::string::npos || a1 == std::string::npos) {
                        return std::nullopt;
                    }
                    std::vector<double> vals;
                    std::vector<bool> ok;
                    parseNullableDoubleArray(feat, a0, a1, vals, ok);
                    for (size_t k = vals.size(); k-- > 0;) {
                        if (ok[k]) {
                            if (k < batchTs.size() && batchTs[k] > tsOut) {
                                tsOut = batchTs[k];
                            }
                            return vals[k];
                        }
                    }
                    return std::nullopt;
                };

                StationObs obs;
                obs.stationId = "TAWES_" + stId;
                obs.latDeg = mit->second.lat;
                obs.lonDeg = mit->second.lon;
                obs.elevationM = mit->second.alt;
                obs.hasElevation = true;

                if (auto tl = extractLatestParam("TL", obs.timestampSec);
                    tl.has_value() && *tl >= -100.0 && *tl <= 70.0) {
                    obs.tempC = *tl;
                }
                if (auto ff = extractLatestParam("FF", obs.timestampSec);
                    ff.has_value() && *ff >= 0.0 && *ff <= 100.0) {
                    obs.windSpeedMs = *ff;
                }
                if (auto dd = extractLatestParam("DD", obs.timestampSec);
                    dd.has_value() && *dd >= 0.0 && *dd <= 360.0) {
                    obs.windDirDeg = *dd;
                }
                if (auto gl = extractLatestParam("GLOW", obs.timestampSec);
                    gl.has_value() && *gl >= 0.0 && *gl <= 1600.0) {
                    obs.solarWm2 = *gl;
                }
                if (auto rf = extractLatestParam("RF", obs.timestampSec);
                    rf.has_value() && *rf >= 0.5 && *rf <= 100.5) {
                    obs.humidityPct = std::clamp(*rf, 0.0, 100.0);
                }
                if (auto p = extractLatestParam("P", obs.timestampSec);
                    p.has_value() && *p >= 500.0 && *p <= 1100.0) {
                    obs.pressureHpa = *p;
                    obs.pressureRef = 2; // PressureRef::Station (never PRED)
                }
                if (auto rr = extractLatestParam("RR", obs.timestampSec);
                    rr.has_value() && *rr >= 0.0 && *rr * 6.0 <= 500.0) {
                    obs.precipMmH = *rr * 6.0; // mm/10min -> mm/h
                }

                if (obs.tempC.has_value() || obs.windSpeedMs.has_value() ||
                    obs.solarWm2.has_value() || obs.humidityPct.has_value() ||
                    obs.pressureHpa.has_value() || obs.precipMmH.has_value()) {
                    out.push_back(std::move(obs));
                }
            }
        }
        return !out.empty();
    }

    bool supportsHistory(WeatherVar var) const override {
        return var == WeatherVar::Temperature || var == WeatherVar::SolarGhi ||
               var == WeatherVar::WindSpeed || var == WeatherVar::Pressure ||
               var == WeatherVar::Humidity || var == WeatherVar::Precip;
    }

    bool fetchHistory(const std::vector<std::string> &stationIds,
                      WeatherVar var, int64_t startUtc, int64_t endUtc,
                      const std::string &cacheDir, std::vector<DataPoint> &out,
                      std::function<void(float)> progressCb) override {
        out.clear();
        if (stationIds.empty() || endUtc < startUtc || !supportsHistory(var)) {
            return false;
        }

        const char *tawesParam = "TL";
        const char *klimaParam = "tl";
        const char *tawesTag = "TL";
        const char *klimaTag = "tl";
        if (var == WeatherVar::SolarGhi) {
            tawesParam = "GLOW";
            klimaParam = "cglo";
            tawesTag = "GLOW";
            klimaTag = "cglo";
        } else if (var == WeatherVar::WindSpeed) {
            tawesParam = "FF";
            klimaParam = "ff";
            tawesTag = "FF";
            klimaTag = "ff";
        } else if (var == WeatherVar::Precip) {
            tawesParam = "RR";
            klimaParam = "rr";
            tawesTag = "RR";
            klimaTag = "rr";
        } else if (var == WeatherVar::Humidity) {
            tawesParam = "TL,RF";
            klimaParam = "tl,rf";
            tawesTag = "TL_RF";
            klimaTag = "tl_rf";
        } else if (var == WeatherVar::Pressure) {
            tawesParam = "P,TL,RF";
            klimaParam = "p,tl,rf";
            tawesTag = "P_TL_RF";
            klimaTag = "p_tl_rf";
        }

        const fs::path baseDir =
            cacheDir.empty() ? fs::path(".cache/data") : fs::path(cacheDir);
        const fs::path dir = baseDir / "europe" / "tawes";
        const fs::path histDir = baseDir / "europe" / "tawes_hist";

        std::unordered_map<std::string, Meta> tawesMeta;
        loadMeta(dir, tawesMeta);

        const int64_t nowSec =
            std::chrono::duration_cast<std::chrono::seconds>(
                std::chrono::system_clock::now().time_since_epoch())
                .count();
        const bool useKlimaHourly =
            ((endUtc - startUtc) > 14 * 86400) ||
            (startUtc < nowSec - 20 * 86400);

        std::vector<KlimaStation> klimaStations;
        if (useKlimaHourly) {
            loadKlimaMeta(dir, klimaStations);
        }

        const std::string startStr = formatUtcIsoMinute(startUtc);
        const std::string endStr = formatUtcIsoMinute(endUtc);
        const int ttl = (endUtc < nowSec - 86400) ? (7 * 86400) : (15 * 60);

        auto extractParamArrays = [](const std::string &body,
                                     const char *paramKey,
                                     std::vector<double> &vals,
                                     std::vector<bool> &ok) {
            vals.clear();
            ok.clear();
            const std::string pPat = std::string("\"") + paramKey + "\"";
            if (const size_t pk = body.find(pPat); pk != std::string::npos) {
                const size_t dk = body.find("\"data\"", pk);
                const size_t a0 = (dk != std::string::npos) ? body.find('[', dk)
                                                            : std::string::npos;
                const size_t a1 = (a0 != std::string::npos)
                                      ? findMatchingBracket(body, a0, '[', ']')
                                      : std::string::npos;
                if (a0 != std::string::npos && a1 != std::string::npos) {
                    parseNullableDoubleArray(body, a0, a1, vals, ok);
                }
            }
        };

        auto parseGeoJsonSeries = [&](const std::string &body,
                                      bool isKlimaHourly,
                                      const std::string &outSid,
                                      const Meta &m) -> size_t {
            std::vector<std::string> tsStrs;
            if (const size_t tk = body.find("\"timestamps\"");
                tk != std::string::npos) {
                const size_t a0 = body.find('[', tk);
                const size_t a1 = (a0 != std::string::npos)
                                      ? findMatchingBracket(body, a0, '[', ']')
                                      : std::string::npos;
                if (a0 != std::string::npos && a1 != std::string::npos) {
                    parseStringArray(body, a0, a1, tsStrs);
                }
            }

            std::vector<double> vMain, vAuxT, vAuxRh;
            std::vector<bool> okMain, okAuxT, okAuxRh;
            if (var == WeatherVar::Humidity) {
                extractParamArrays(body, isKlimaHourly ? "tl" : "TL", vAuxT,
                                   okAuxT);
                extractParamArrays(body, isKlimaHourly ? "rf" : "RF", vMain,
                                   okMain);
            } else if (var == WeatherVar::Pressure) {
                extractParamArrays(body, isKlimaHourly ? "p" : "P", vMain,
                                   okMain);
                extractParamArrays(body, isKlimaHourly ? "tl" : "TL", vAuxT,
                                   okAuxT);
                extractParamArrays(body, isKlimaHourly ? "rf" : "RF", vAuxRh,
                                   okAuxRh);
            } else {
                const char *pk = isKlimaHourly ? klimaParam : tawesParam;
                extractParamArrays(body, pk, vMain, okMain);
            }

            size_t added = 0;
            const size_t cnt = std::min(tsStrs.size(), vMain.size());
            for (size_t k = 0; k < cnt; ++k) {
                if (!okMain[k]) continue;
                int64_t ts = 0;
                if (!parseIsoUtcTimestamp(tsStrs[k], ts)) continue;
                if (ts < startUtc || ts > endUtc) continue;

                double outVal = vMain[k];
                int64_t outTs = ts;
                if (var == WeatherVar::SolarGhi) {
                    double wm2 = 0.0;
                    int64_t midTs = ts;
                    if (isKlimaHourly) {
                        if (!normalizeSolarWm2(outVal, SolarUnit::Wm2, 3600, ts,
                                               wm2, midTs)) {
                            continue;
                        }
                    } else {
                        if (!normalizeSolarWm2(outVal, SolarUnit::Wm2, 600, ts,
                                               wm2, midTs)) {
                            continue;
                        }
                    }
                    outVal = wm2;
                    outTs = midTs;
                } else if (var == WeatherVar::Precip) {
                    outVal = isKlimaHourly ? outVal : (outVal * 6.0);
                    if (outVal < 0.0 || outVal > 500.0) continue;
                } else if (var == WeatherVar::Humidity) {
                    if (k >= vAuxT.size() || !okAuxT[k]) continue;
                    const double tC = vAuxT[k];
                    const double rh = vMain[k];
                    if (tC < -60.0 || tC > 55.0 || rh < 0.5 || rh > 100.5) {
                        continue;
                    }
                    outVal = HumidityBaseline::dewPointFromTempRh(
                        tC, std::min(rh, 100.0));
                } else if (var == WeatherVar::Pressure) {
                    if (outVal < 500.0 || outVal > 1100.0) continue;
                    const double tC = (k < vAuxT.size() && okAuxT[k])
                                          ? vAuxT[k]
                                          : ChelsaBaseline::fallbackTempC(
                                                m.lat, m.alt);
                    const double rh = (k < vAuxRh.size() && okAuxRh[k])
                                          ? std::clamp(vAuxRh[k], 0.0, 100.0)
                                          : 50.0;
                    double mslp = 0.0;
                    if (!PressureBaseline::normalizeToMslp(
                            outVal, PressureRef::Station, m.alt, tC, m.lat,
                            mslp, rh, true)) {
                        continue;
                    }
                    outVal = mslp;
                }

                DataPoint dp;
                dp.stationId = outSid;
                dp.latDeg = m.lat;
                dp.lonDeg = m.lon;
                dp.elevationM = m.alt;
                dp.value = outVal;
                dp.timestampSec = outTs;
                out.push_back(std::move(dp));
                ++added;
            }
            return added;
        };

        for (size_t i = 0; i < stationIds.size(); ++i) {
            const std::string &sid = stationIds[i];
            if (sid.rfind("TAWES_", 0) == 0) {
                const std::string rawId = sid.substr(6);
                const auto mit = tawesMeta.find(rawId);
                if (mit != tawesMeta.end()) {
                    size_t added = 0;
                    if (useKlimaHourly && !klimaStations.empty()) {
                        // Find nearest klima-v2-1h station (< 5 km)
                        const double cosLat =
                            std::cos(mit->second.lat * (3.14159265358979 / 180.0));
                        int bestKlimaId = -1;
                        double bestDistKm2 = 25.0; // 5 km squared
                        for (const auto &ks : klimaStations) {
                            const double dLatKm =
                                (ks.lat - mit->second.lat) * 111.32;
                            const double dLonKm =
                                (ks.lon - mit->second.lon) * 111.32 * cosLat;
                            const double d2 = dLatKm * dLatKm + dLonKm * dLonKm;
                            if (d2 < bestDistKm2) {
                                bestDistKm2 = d2;
                                bestKlimaId = ks.id;
                            }
                        }
                        if (bestKlimaId >= 0) {
                            const std::string url =
                                "https://dataset.api.hub.geosphere.at/v1/"
                                "station/historical/klima-v2-1h?parameters=" +
                                std::string(klimaParam) + "&start=" + startStr +
                                "&end=" + endStr + "&station_ids=" +
                                std::to_string(bestKlimaId);
                            std::string body;
                            if (fetchCachedFile(
                                    histDir /
                                        ("klima_" + std::to_string(bestKlimaId) +
                                         "_" + klimaTag + "_" +
                                         std::to_string(startUtc) + "_" +
                                         std::to_string(endUtc) + ".json"),
                                    url, ttl, body, 30L)) {
                                added = parseGeoJsonSeries(body, true, sid,
                                                           mit->second);
                            }
                        }
                    }

                    if (added == 0) {
                        const std::string url =
                            "https://dataset.api.hub.geosphere.at/v1/station/"
                            "historical/tawes-v1-10min?parameters=" +
                            std::string(tawesParam) + "&start=" + startStr +
                            "&end=" + endStr + "&station_ids=" + rawId;
                        std::string body;
                        if (fetchCachedFile(
                                histDir / ("tawes_" + rawId + "_" + tawesTag +
                                           "_" + std::to_string(startUtc) +
                                           "_" + std::to_string(endUtc) +
                                           ".json"),
                                url, ttl, body, 25L)) {
                            parseGeoJsonSeries(body, false, sid, mit->second);
                        }
                    }
                }
            }
            if (progressCb) {
                progressCb(static_cast<float>(i + 1) /
                           static_cast<float>(stationIds.size()));
            }
        }
        return !out.empty();
    }

  private:
    struct Meta {
        double lat{0.0};
        double lon{0.0};
        double alt{0.0};
    };

    struct KlimaStation {
        int id{0};
        double lat{0.0};
        double lon{0.0};
        double alt{0.0};
    };

    void loadKlimaMeta(const fs::path &dir, std::vector<KlimaStation> &out) {
        out.clear();
        std::string body;
        if (!fetchCachedFile(
                dir / "klima_v2_1h_metadata.json",
                "https://dataset.api.hub.geosphere.at/v1/station/historical/"
                "klima-v2-1h/metadata",
                kMetadataTtlSeconds, body, 20L)) {
            return;
        }
        const size_t stKey = body.find("\"stations\"");
        if (stKey == std::string::npos) return;
        const size_t a0 = body.find('[', stKey);
        if (a0 == std::string::npos) return;
        const size_t a1 = findMatchingBracket(body, a0, '[', ']');
        if (a1 == std::string::npos) return;

        size_t pos = a0 + 1;
        while (pos < a1) {
            const size_t o0 = body.find('{', pos);
            if (o0 == std::string::npos || o0 >= a1) break;
            const size_t o1 = findMatchingBracket(body, o0, '{', '}');
            if (o1 == std::string::npos || o1 > a1) break;
            const std::string obj = body.substr(o0, o1 - o0 + 1);
            pos = o1 + 1;

            double idD = 0.0, lat = 0.0, lon = 0.0, alt = 0.0;
            bool active = true;
            if (extractJsonNumber(obj, "id", idD) &&
                extractJsonNumber(obj, "lat", lat) &&
                extractJsonNumber(obj, "lon", lon)) {
                extractJsonNumber(obj, "altitude", alt);
                extractJsonBool(obj, "is_active", active);
                if (active) {
                    out.push_back(
                        {static_cast<int>(std::llround(idD)), lat, lon, alt});
                }
            }
        }
    }

    bool loadMeta(const fs::path &dir,
                  std::unordered_map<std::string, Meta> &out) {
        std::string body;
        if (!fetchCachedFile(
                dir / "tawes_metadata.json",
                "https://dataset.api.hub.geosphere.at/v1/station/current/"
                "tawes-v1-10min/metadata",
                kMetadataTtlSeconds, body, 15L)) {
            return false;
        }
        const size_t stKey = body.find("\"stations\"");
        if (stKey == std::string::npos) return false;
        const size_t a0 = body.find('[', stKey);
        if (a0 == std::string::npos) return false;
        const size_t a1 = findMatchingBracket(body, a0, '[', ']');
        if (a1 == std::string::npos) return false;

        size_t pos = a0 + 1;
        while (pos < a1) {
            const size_t o0 = body.find('{', pos);
            if (o0 == std::string::npos || o0 >= a1) break;
            const size_t o1 = findMatchingBracket(body, o0, '{', '}');
            if (o1 == std::string::npos || o1 > a1) break;
            const std::string obj = body.substr(o0, o1 - o0 + 1);
            pos = o1 + 1;

            std::string id;
            Meta m;
            bool active = true;
            if (extractJsonString(obj, "id", id) &&
                extractJsonNumber(obj, "lat", m.lat) &&
                extractJsonNumber(obj, "lon", m.lon)) {
                extractJsonNumber(obj, "altitude", m.alt);
                extractJsonBool(obj, "is_active", active);
                if (active && !id.empty()) out[id] = m;
            }
        }
        return !out.empty();
    }
};

// ============================================================================
// 5. Switzerland — MeteoSwiss SwissMetNet (VQHA80: Temp, Solar, Wind, RH, P)
// ============================================================================
class MeteoSwissProvider : public IStationProvider {
  public:
    std::string name() const override { return "SwissMetNet"; }
    GeoBounds bounds() const override { return {45.7, 47.9, 5.8, 10.6}; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::SolarGhi | VarMask::Wind |
               VarMask::Humidity | VarMask::Pressure | VarMask::Precip;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        const fs::path baseDir =
            cacheDir.empty() ? fs::path(".cache/data") : fs::path(cacheDir);
        const fs::path dir = baseDir / "europe" / "meteoswiss";

        std::string metaBody, obsBody;
        if (!fetchCachedFile(
                dir / "stations.csv",
                "https://data.geo.admin.ch/ch.meteoschweiz.messnetz-automatisch/"
                "ch.meteoschweiz.messnetz-automatisch_en.csv",
                kMetadataTtlSeconds, metaBody, 15L)) {
            return false;
        }
        if (!fetchCachedFile(
                dir / "VQHA80.csv",
                "https://data.geo.admin.ch/ch.meteoschweiz.messwerte-aktuell/"
                "VQHA80.csv",
                kLiveTtlSeconds, obsBody, 15L)) {
            return false;
        }

        struct Meta {
            double lat{0.0};
            double lon{0.0};
            double alt{0.0};
        };
        std::unordered_map<std::string, Meta> meta;
        {
            int iAbbr = -1, iLat = -1, iLon = -1, iAlt = -1;
            bool hdr = false;
            std::vector<std::string> cols;
            size_t pos = 0;
            while (pos < metaBody.size()) {
                size_t eol = metaBody.find('\n', pos);
                if (eol == std::string::npos) eol = metaBody.size();
                const std::string line = metaBody.substr(pos, eol - pos);
                pos = (eol < metaBody.size()) ? (eol + 1) : metaBody.size();
                if (line.empty()) continue;
                splitDelimitedLine(line, ';', cols);
                if (!hdr) {
                    for (size_t i = 0; i < cols.size(); ++i) {
                        const std::string k = toLowerCopy(trimCopy(cols[i]));
                        if (k == "abbr." || k == "abbr")
                            iAbbr = static_cast<int>(i);
                        else if (k == "latitude") iLat = static_cast<int>(i);
                        else if (k == "longitude") iLon = static_cast<int>(i);
                        else if (k.find("station height") != std::string::npos)
                            iAlt = static_cast<int>(i);
                    }
                    if (iAbbr >= 0 && iLat >= 0 && iLon >= 0) hdr = true;
                    continue;
                }
                if (static_cast<int>(cols.size()) <=
                    std::max({iAbbr, iLat, iLon})) {
                    continue;
                }
                Meta m;
                if (parseDoubleStrict(cols[iLat], m.lat) &&
                    parseDoubleStrict(cols[iLon], m.lon)) {
                    if (iAlt >= 0 && static_cast<int>(cols.size()) > iAlt) {
                        parseDoubleStrict(cols[iAlt], m.alt);
                    }
                    const std::string abbr = trimCopy(cols[iAbbr]);
                    if (!abbr.empty()) meta[abbr] = m;
                }
            }
        }

        int iStn = -1, iDate = -1, iTemp = -1, iSolar = -1, iWspd = -1,
            iWdir = -1, iRh = -1, iPres = -1;
        bool hdr = false;
        std::vector<std::string> cols;
        size_t pos = 0;
        while (pos < obsBody.size()) {
            size_t eol = obsBody.find('\n', pos);
            if (eol == std::string::npos) eol = obsBody.size();
            const std::string line = obsBody.substr(pos, eol - pos);
            pos = (eol < obsBody.size()) ? (eol + 1) : obsBody.size();
            if (line.empty()) continue;
            splitDelimitedLine(line, ';', cols);
            if (!hdr) {
                for (size_t i = 0; i < cols.size(); ++i) {
                    const std::string k = toLowerCopy(trimCopy(cols[i]));
                    if (k.find("station") != std::string::npos)
                        iStn = static_cast<int>(i);
                    else if (k == "date") iDate = static_cast<int>(i);
                    else if (k == "tre200s0") iTemp = static_cast<int>(i);
                    else if (k == "gre000z0") iSolar = static_cast<int>(i);
                    else if (k == "fu3010z0") iWspd = static_cast<int>(i);
                    else if (k == "dkl010z0") iWdir = static_cast<int>(i);
                    else if (k == "ure200s0") iRh = static_cast<int>(i);
                    else if (k == "pp0qffs0") iPres = static_cast<int>(i);
                }
                if (iStn >= 0 && iDate >= 0) hdr = true;
                continue;
            }
            if (static_cast<int>(cols.size()) <= std::max(iStn, iDate)) {
                continue;
            }
            const std::string abbr = trimCopy(cols[iStn]);
            const auto mit = meta.find(abbr);
            if (mit == meta.end()) continue;

            StationObs obs;
            obs.stationId = "SMN_" + abbr;
            obs.latDeg = mit->second.lat;
            obs.lonDeg = mit->second.lon;
            obs.elevationM = mit->second.alt;
            parseIsoUtcTimestamp(cols[iDate], obs.timestampSec);

            double v = 0.0;
            if (iTemp >= 0 && static_cast<int>(cols.size()) > iTemp &&
                parseDoubleStrict(cols[iTemp], v) && v >= -100.0 && v <= 70.0) {
                obs.tempC = v;
            }
            if (iSolar >= 0 && static_cast<int>(cols.size()) > iSolar &&
                parseDoubleStrict(cols[iSolar], v) && v >= 0.0 && v <= 1600.0) {
                obs.solarWm2 = v;
            }
            if (iWspd >= 0 && static_cast<int>(cols.size()) > iWspd &&
                parseDoubleStrict(cols[iWspd], v) && v >= 0.0 && v <= 360.0) {
                // VQHA80 fu3010z0 is in km/h -> m/s
                obs.windSpeedMs = v / 3.6;
            }
            if (iWdir >= 0 && static_cast<int>(cols.size()) > iWdir &&
                parseDoubleStrict(cols[iWdir], v) && v >= 0.0 && v <= 360.0) {
                obs.windDirDeg = v;
            }
            if (iRh >= 0 && static_cast<int>(cols.size()) > iRh &&
                parseDoubleStrict(cols[iRh], v) && v >= 0.0 && v <= 100.0) {
                obs.humidityPct = v;
            }
            if (iPres >= 0 && static_cast<int>(cols.size()) > iPres &&
                parseDoubleStrict(cols[iPres], v) && v >= 850.0 &&
                v <= 1100.0) {
                obs.pressureHpa = v;
            }

            if (obs.tempC.has_value() || obs.solarWm2.has_value() ||
                obs.windSpeedMs.has_value()) {
                out.push_back(std::move(obs));
            }
        }
        return !out.empty();
    }
};

// ============================================================================
// 6. Italy — FVG Protezione Civile (Temp=2, Wind=10, Solar=18 + History)
// ============================================================================
class FvgProtezioneCivileProvider : public IStationProvider {
  public:
    std::string name() const override { return "FVG-PC"; }
    GeoBounds bounds() const override { return {45.5, 46.7, 12.2, 14.0}; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::SolarGhi | VarMask::Wind |
               VarMask::Humidity | VarMask::Pressure | VarMask::Precip;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        const fs::path baseDir =
            cacheDir.empty() ? fs::path(".cache/data") : fs::path(cacheDir);
        const fs::path dir = baseDir / "europe" / "fvg";

        std::unordered_map<int, Meta> meta;
        loadStations(dir, meta);

        const int64_t nowSec =
            std::chrono::duration_cast<std::chrono::seconds>(
                std::chrono::system_clock::now().time_since_epoch())
                .count();
        const std::string fromStr = formatUtcIsoSec(nowSec - 7200);

        std::unordered_map<int, StationObs> byId;
        auto ingestSensor = [&](int sensorId, const char *cacheName,
                                auto setter) {
            std::string body;
            const std::string url =
                "https://monitor.protezionecivile.fvg.it/api/measures?sensor_id=" +
                std::to_string(sensorId) + "&from=" + fromStr;
            if (!fetchCachedFile(dir / cacheName, url, kLiveTtlSeconds, body,
                                 20L)) {
                return;
            }
            const size_t mk = body.find("\"measures\"");
            if (mk == std::string::npos) return;
            const size_t a0 = body.find('[', mk);
            if (a0 == std::string::npos) return;
            const size_t a1 = findMatchingBracket(body, a0, '[', ']');
            if (a1 == std::string::npos) return;

            std::unordered_map<int, std::pair<int64_t, double>> latestVal;
            std::unordered_map<int, std::pair<double, double>> coords;
            size_t pos = a0 + 1;
            while (pos < a1) {
                const size_t o0 = body.find('{', pos);
                if (o0 == std::string::npos || o0 >= a1) break;
                const size_t o1 = findMatchingBracket(body, o0, '{', '}');
                if (o1 == std::string::npos || o1 > a1) break;
                const std::string obj = body.substr(o0, o1 - o0 + 1);
                pos = o1 + 1;

                double sidD = 0.0, lat = 0.0, lon = 0.0, val = 0.0;
                std::string dtStr;
                if (!extractJsonNumber(obj, "station_id", sidD) ||
                    !extractJsonNumber(obj, "value", val) ||
                    !extractJsonString(obj, "dt", dtStr)) {
                    continue;
                }
                int64_t ts = 0;
                if (!parseIsoUtcTimestamp(dtStr, ts)) continue;
                const int sid = static_cast<int>(std::llround(sidD));

                if (extractJsonNumber(obj, "lat", lat) &&
                    extractJsonNumber(obj, "lon", lon)) {
                    coords[sid] = {lat, lon};
                }
                auto it = latestVal.find(sid);
                if (it == latestVal.end() || ts >= it->second.first) {
                    latestVal[sid] = {ts, val};
                }
            }

            for (const auto &kv : latestVal) {
                const int sid = kv.first;
                auto &obs = byId[sid];
                if (obs.stationId.empty()) {
                    obs.stationId = "FVG_" + std::to_string(sid);
                    if (const auto mit = meta.find(sid); mit != meta.end()) {
                        obs.latDeg = mit->second.lat;
                        obs.lonDeg = mit->second.lon;
                        obs.elevationM = mit->second.alt;
                        obs.hasElevation = true;
                    } else if (const auto cit = coords.find(sid);
                               cit != coords.end()) {
                        obs.latDeg = cit->second.first;
                        obs.lonDeg = cit->second.second;
                    }
                }
                if (kv.second.first > obs.timestampSec) {
                    obs.timestampSec = kv.second.first;
                }
                setter(obs, kv.second.second);
            }
        };

        ingestSensor(2, "measures_temp.json", [](StationObs &o, double v) {
            if (v >= -50.0 && v <= 55.0) o.tempC = v;
        });
        ingestSensor(6, "measures_wind.json", [](StationObs &o, double v) {
            if (v >= 0.0 && v <= 80.0) o.windSpeedMs = v;
        });
        ingestSensor(5, "measures_wind_dir.json", [](StationObs &o, double v) {
            if (v >= 0.0 && v <= 360.0) o.windDirDeg = v;
        });
        ingestSensor(18, "measures_solar.json", [](StationObs &o, double v) {
            if (v >= 0.0 && v <= 1600.0) o.solarWm2 = v;
        });
        ingestSensor(3, "measures_rh.json", [](StationObs &o, double v) {
            if (v >= 0.5 && v <= 100.5) {
                o.humidityPct = std::clamp(v, 0.0, 100.0);
            }
        });
        ingestSensor(17, "measures_pressure.json", [](StationObs &o, double v) {
            if (v >= 500.0 && v <= 1100.0) {
                o.pressureHpa = v;
                o.pressureRef = 2; // PressureRef::Station
            }
        });
        ingestSensor(1, "measures_precip.json", [](StationObs &o, double v) {
            const double mmh = v * 4.0; // RR is mm/15min -> mm/h
            if (mmh >= 0.0 && mmh <= 500.0) o.precipMmH = mmh;
        });

        out.reserve(byId.size());
        for (auto &kv : byId) {
            const auto &o = kv.second;
            if ((o.latDeg != 0.0 || o.lonDeg != 0.0) &&
                (o.tempC.has_value() || o.windSpeedMs.has_value() ||
                 o.solarWm2.has_value() || o.humidityPct.has_value() ||
                 o.pressureHpa.has_value() || o.precipMmH.has_value())) {
                out.push_back(std::move(kv.second));
            }
        }
        return !out.empty();
    }

    bool supportsHistory(WeatherVar var) const override {
        return var == WeatherVar::Temperature || var == WeatherVar::SolarGhi ||
               var == WeatherVar::WindSpeed || var == WeatherVar::Humidity ||
               var == WeatherVar::Pressure || var == WeatherVar::Precip;
    }

    bool fetchHistory(const std::vector<std::string> &stationIds,
                      WeatherVar var, int64_t startUtc, int64_t endUtc,
                      const std::string &cacheDir, std::vector<DataPoint> &out,
                      std::function<void(float)> progressCb) override {
        out.clear();
        if (stationIds.empty() || endUtc < startUtc || !supportsHistory(var)) {
            return false;
        }
        const int sensorId = (var == WeatherVar::Temperature) ? 2
                             : (var == WeatherVar::SolarGhi)  ? 18
                             : (var == WeatherVar::WindSpeed) ? 6
                             : (var == WeatherVar::Humidity)  ? 3
                             : (var == WeatherVar::Pressure)  ? 17
                                                              : 1; // Precip RR
        const fs::path baseDir =
            cacheDir.empty() ? fs::path(".cache/data") : fs::path(cacheDir);
        const fs::path dir = baseDir / "europe" / "fvg";
        const fs::path histDir = baseDir / "fvg_hist";

        std::unordered_map<int, Meta> meta;
        loadStations(dir, meta);

        // Build calendar-month chunks so every request stays well below FVG's
        // 10,000-row API cap (~2,880 15-min rows per month) and caches cleanly.
        struct MonthChunk {
            int y{0};
            int m{0};
            int64_t startSec{0};
            int64_t endSec{0};
        };
        std::vector<MonthChunk> chunks;
        {
            int sy = 0, sm = 0, sd = 0, ey = 0, em = 0, ed = 0;
            unixToUtcDate(startUtc, sy, sm, sd);
            unixToUtcDate(endUtc, ey, em, ed);
            int y = sy, m = sm;
            while (y < ey || (y == ey && m <= em)) {
                int ny = y, nm = m + 1;
                if (nm > 12) {
                    nm = 1;
                    ++ny;
                }
                const int64_t mStart =
                    daysFromCivil(y, static_cast<unsigned>(m), 1u) * 86400;
                const int64_t mEnd =
                    daysFromCivil(ny, static_cast<unsigned>(nm), 1u) * 86400 -
                    1;
                chunks.push_back({y, m, mStart, mEnd});
                y = ny;
                m = nm;
            }
        }

        const int64_t nowSec =
            std::chrono::duration_cast<std::chrono::seconds>(
                std::chrono::system_clock::now().time_since_epoch())
                .count();

        // Build worklist of (stationId, monthChunk) pairs
        struct Task {
            std::string sidStr;
            int sid{0};
            MonthChunk chunk;
        };
        std::vector<Task> tasks;
        for (const auto &sidStr : stationIds) {
            if (sidStr.rfind("FVG_", 0) != 0) continue;
            const int sid = std::atoi(sidStr.substr(4).c_str());
            if (sid <= 0) continue;
            for (const auto &ch : chunks) {
                tasks.push_back({sidStr, sid, ch});
            }
        }
        if (tasks.empty()) return false;

        auto fetchFvgSeries = [&](int sid, int sId, const MonthChunk &chunk,
                                  int ttl,
                                  std::vector<std::pair<int64_t, double>> &rows) {
            rows.clear();
            char ymBuf[16];
            std::snprintf(ymBuf, sizeof(ymBuf), "%04d%02d", chunk.y, chunk.m);
            const fs::path cachePath =
                histDir / ("fvg_" + std::to_string(sid) + "_s" +
                           std::to_string(sId) + "_" + ymBuf + ".json");
            const std::string url =
                "https://monitor.protezionecivile.fvg.it/api/measures?"
                "sensor_id=" +
                std::to_string(sId) + "&station_id=" + std::to_string(sid) +
                "&from=" + formatUtcIsoSec(chunk.startSec) +
                "&to=" + formatUtcIsoSec(chunk.endSec);

            std::string body;
            if (!fetchCachedFile(cachePath, url, ttl, body, 25L)) return;
            const size_t mk = body.find("\"measures\"");
            const size_t a0 = (mk != std::string::npos) ? body.find('[', mk)
                                                        : std::string::npos;
            const size_t a1 = (a0 != std::string::npos)
                                  ? findMatchingBracket(body, a0, '[', ']')
                                  : std::string::npos;
            if (a0 == std::string::npos || a1 == std::string::npos) return;

            rows.reserve(3000);
            size_t pos = a0 + 1;
            while (pos < a1) {
                const size_t o0 = body.find('{', pos);
                if (o0 == std::string::npos || o0 >= a1) break;
                const size_t o1 = findMatchingBracket(body, o0, '{', '}');
                if (o1 == std::string::npos || o1 > a1) break;
                const std::string obj = body.substr(o0, o1 - o0 + 1);
                pos = o1 + 1;

                double val = 0.0;
                std::string dtStr;
                int64_t ts = 0;
                if (!extractJsonNumber(obj, "value", val) ||
                    !extractJsonString(obj, "dt", dtStr) ||
                    !parseIsoUtcTimestamp(dtStr, ts)) {
                    continue;
                }
                if (ts < startUtc || ts > endUtc) continue;
                rows.emplace_back(ts, val);
            }
        };

        std::atomic<size_t> nextIdx{0};
        std::atomic<size_t> doneCount{0};
        std::mutex outMutex;
        const size_t nThreads = std::min<size_t>(4, tasks.size());
        std::vector<std::thread> workers;
        workers.reserve(nThreads);

        for (size_t t = 0; t < nThreads; ++t) {
            workers.emplace_back([&]() {
                std::vector<std::pair<int64_t, double>> mainRows, tempRows;
                std::unordered_map<int64_t, double> tempByTs;
                while (true) {
                    const size_t ti =
                        nextIdx.fetch_add(1, std::memory_order_relaxed);
                    if (ti >= tasks.size()) break;

                    const Task &tk = tasks[ti];
                    const int ttl = (tk.chunk.endSec < nowSec - 86400)
                                        ? (30 * 86400)
                                        : (15 * 60);

                    const auto mit = meta.find(tk.sid);
                    const bool hasMeta = (mit != meta.end());
                    const double lat = hasMeta ? mit->second.lat : 0.0;
                    const double lon = hasMeta ? mit->second.lon : 0.0;
                    const double alt = hasMeta ? mit->second.alt : 0.0;

                    if (var != WeatherVar::Pressure || hasMeta) {
                        fetchFvgSeries(tk.sid, sensorId, tk.chunk, ttl,
                                       mainRows);
                        if (!mainRows.empty() &&
                            (var == WeatherVar::Humidity ||
                             var == WeatherVar::Pressure)) {
                            fetchFvgSeries(tk.sid, 2, tk.chunk, ttl, tempRows);
                            tempByTs.clear();
                            tempByTs.reserve(tempRows.size());
                            for (const auto &tr : tempRows) {
                                if (tr.second >= -50.0 && tr.second <= 55.0) {
                                    tempByTs[tr.first] = tr.second;
                                }
                            }
                        }

                        std::vector<DataPoint> localPts;
                        localPts.reserve(mainRows.size());
                        for (const auto &mr : mainRows) {
                            const int64_t ts = mr.first;
                            double val = mr.second;
                            if (var == WeatherVar::Temperature) {
                                if (val < -50.0 || val > 55.0) continue;
                            } else if (var == WeatherVar::SolarGhi) {
                                if (val < 0.0 || val > 1600.0) continue;
                            } else if (var == WeatherVar::WindSpeed) {
                                if (val < 0.0 || val > 80.0) continue;
                            } else if (var == WeatherVar::Precip) {
                                val *= 4.0; // RR is mm/15min -> mm/h
                                if (val < 0.0 || val > 500.0) continue;
                            } else if (var == WeatherVar::Humidity) {
                                if (val < 0.5 || val > 100.5) continue;
                                const auto tit = tempByTs.find(ts);
                                if (tit == tempByTs.end()) continue;
                                val = HumidityBaseline::dewPointFromTempRh(
                                    tit->second, std::min(val, 100.0));
                            } else if (var == WeatherVar::Pressure) {
                                if (val < 500.0 || val > 1100.0) continue;
                                const auto tit = tempByTs.find(ts);
                                const double tC =
                                    (tit != tempByTs.end())
                                        ? tit->second
                                        : ChelsaBaseline::fallbackTempC(lat,
                                                                        alt);
                                double mslp = 0.0;
                                if (!PressureBaseline::normalizeToMslp(
                                        val, PressureRef::Station, alt, tC, lat,
                                        mslp, 50.0, true)) {
                                    continue;
                                }
                                val = mslp;
                            }

                            DataPoint dp;
                            dp.stationId = tk.sidStr;
                            dp.latDeg = lat;
                            dp.lonDeg = lon;
                            dp.elevationM = alt;
                            dp.value = val;
                            dp.timestampSec = ts;
                            localPts.push_back(std::move(dp));
                        }

                        if (!localPts.empty()) {
                            std::lock_guard<std::mutex> lk(outMutex);
                            out.insert(
                                out.end(),
                                std::make_move_iterator(localPts.begin()),
                                std::make_move_iterator(localPts.end()));
                        }
                    }

                    const size_t done =
                        doneCount.fetch_add(1, std::memory_order_relaxed) + 1;
                    if (progressCb) {
                        std::lock_guard<std::mutex> lk(outMutex);
                        progressCb(static_cast<float>(done) /
                                   static_cast<float>(tasks.size()));
                    }
                }
            });
        }
        for (auto &w : workers) {
            if (w.joinable()) w.join();
        }
        return !out.empty();
    }

  private:
    struct Meta {
        double lat{0.0};
        double lon{0.0};
        double alt{0.0};
    };

    void loadStations(const fs::path &dir,
                      std::unordered_map<int, Meta> &out) {
        std::string body;
        if (!fetchCachedFile(
                dir / "stations.json",
                "https://monitor.protezionecivile.fvg.it/api/stations",
                kMetadataTtlSeconds, body, 15L)) {
            return;
        }
        const size_t sk = body.find("\"stations\"");
        if (sk == std::string::npos) return;
        const size_t a0 = body.find('[', sk);
        if (a0 == std::string::npos) return;
        const size_t a1 = findMatchingBracket(body, a0, '[', ']');
        if (a1 == std::string::npos) return;

        size_t pos = a0 + 1;
        while (pos < a1) {
            const size_t o0 = body.find('{', pos);
            if (o0 == std::string::npos || o0 >= a1) break;
            const size_t o1 = findMatchingBracket(body, o0, '{', '}');
            if (o1 == std::string::npos || o1 > a1) break;
            const std::string obj = body.substr(o0, o1 - o0 + 1);
            pos = o1 + 1;

            double idD = 0.0;
            Meta m;
            if (extractJsonNumber(obj, "id", idD) &&
                extractJsonNumber(obj, "lat", m.lat) &&
                extractJsonNumber(obj, "lon", m.lon)) {
                extractJsonNumber(obj, "alt", m.alt);
                out[static_cast<int>(std::llround(idD))] = m;
            }
        }
    }
};

// ============================================================================
// 7. Slovenia — ARSO Meteo (XML: Temp, Wind, Solar GHI, RH, Pressure)
// ============================================================================
class ArsoSloveniaProvider : public IStationProvider {
  public:
    std::string name() const override { return "ARSO-SI"; }
    GeoBounds bounds() const override { return {45.3, 46.9, 13.3, 16.7}; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::SolarGhi | VarMask::Wind |
               VarMask::Humidity | VarMask::Pressure | VarMask::Precip;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        const fs::path baseDir =
            cacheDir.empty() ? fs::path(".cache/data") : fs::path(cacheDir);
        std::string xml;
        if (!fetchCachedFile(
                baseDir / "europe" / "arso" / "observationAms_si_latest.xml",
                "https://vreme.arso.gov.si/uploads/probase/www/observ/surface/"
                "text/sl/observationAms_si_latest.xml",
                kLiveTtlSeconds, xml, 15L)) {
            return false;
        }

        size_t pos = 0;
        const std::string openTag = "<metData>";
        const std::string closeTag = "</metData>";
        while (true) {
            const size_t b0 = xml.find(openTag, pos);
            if (b0 == std::string::npos) break;
            const size_t b1 = xml.find(closeTag, b0 + openTag.size());
            if (b1 == std::string::npos) break;
            const std::string blk =
                xml.substr(b0 + openTag.size(), b1 - (b0 + openTag.size()));
            pos = b1 + closeTag.size();

            std::string id, latS, lonS, altS, tsS, valS;
            if (!extractXmlTag(blk, "domain_meteosiId", id) ||
                !extractXmlTag(blk, "domain_lat", latS) ||
                !extractXmlTag(blk, "domain_lon", lonS)) {
                continue;
            }
            double lat = 0.0, lon = 0.0;
            if (!parseDoubleStrict(latS, lat) ||
                !parseDoubleStrict(lonS, lon)) {
                continue;
            }

            StationObs obs;
            obs.stationId = "ARSO_" + id;
            obs.latDeg = lat;
            obs.lonDeg = lon;
            if (extractXmlTag(blk, "domain_altitude", altS)) {
                parseDoubleStrict(altS, obs.elevationM);
            }
            if (extractXmlTag(blk, "valid_UTC", tsS)) {
                parseArsoUtcTimestamp(tsS, obs.timestampSec);
            }

            double v = 0.0;
            if ((extractXmlTag(blk, "t", valS) ||
                 extractXmlTag(blk, "tavg", valS)) &&
                parseDoubleStrict(valS, v) && v >= -60.0 && v <= 55.0) {
                obs.tempC = v;
            }
            if ((extractXmlTag(blk, "gSunRad", valS) ||
                 extractXmlTag(blk, "gSunRadavg", valS)) &&
                parseDoubleStrict(valS, v) && v >= 0.0 && v <= 1600.0) {
                obs.solarWm2 = v;
            }
            if ((extractXmlTag(blk, "ff_val", valS) ||
                 extractXmlTag(blk, "ffavg_val", valS)) &&
                parseDoubleStrict(valS, v) && v >= 0.0 && v <= 80.0) {
                obs.windSpeedMs = v;
            }
            if ((extractXmlTag(blk, "dd_val", valS) ||
                 extractXmlTag(blk, "ddavg_val", valS)) &&
                parseDoubleStrict(valS, v) && v >= 0.0 && v <= 360.0) {
                obs.windDirDeg = v;
            }
            if (extractXmlTag(blk, "rh", valS) && parseDoubleStrict(valS, v) &&
                v >= 0.0 && v <= 100.0) {
                obs.humidityPct = v;
            }
            if (extractXmlTag(blk, "msl", valS) && parseDoubleStrict(valS, v) &&
                v >= 850.0 && v <= 1100.0) {
                obs.pressureHpa = v;
            }

            if (obs.tempC.has_value() || obs.solarWm2.has_value() ||
                obs.windSpeedMs.has_value()) {
                out.push_back(std::move(obs));
            }
        }
        return !out.empty();
    }
};

// ============================================================================
// 8. Italy — Italia Meteo Network (Nationwide Temp, Wind, Solar GHI, RH, P)
// ============================================================================
class ItaliaMeteoNetworkProvider : public IStationProvider {
  public:
    std::string name() const override { return "ITMN"; }
    GeoBounds bounds() const override { return {36.5, 47.2, 6.5, 18.6}; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::SolarGhi | VarMask::Wind |
               VarMask::Humidity | VarMask::Pressure | VarMask::Precip;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        const fs::path baseDir =
            cacheDir.empty() ? fs::path(".cache/data") : fs::path(cacheDir);
        std::string body;
        if (!fetchCachedFile(
                baseDir / "europe" / "itmn" / "stazioni.json",
                "https://www.italiameteonetwork.it/api/v1/stazioni",
                kLiveTtlSeconds, body, 15L)) {
            return false;
        }

        const size_t sk = body.find("\"stazioni\"");
        if (sk == std::string::npos) return false;
        const size_t a0 = body.find('[', sk);
        if (a0 == std::string::npos) return false;
        const size_t a1 = findMatchingBracket(body, a0, '[', ']');
        if (a1 == std::string::npos) return false;

        size_t pos = a0 + 1;
        while (pos < a1) {
            const size_t o0 = body.find('{', pos);
            if (o0 == std::string::npos || o0 >= a1) break;
            const size_t o1 = findMatchingBracket(body, o0, '{', '}');
            if (o1 == std::string::npos || o1 > a1) break;
            const std::string obj = body.substr(o0, o1 - o0 + 1);
            pos = o1 + 1;

            std::string status;
            if (!extractJsonString(obj, "status", status) || status != "ON") {
                continue;
            }

            double idD = 0.0, lat = 0.0, lon = 0.0;
            if (!extractJsonNumber(obj, "id", idD) ||
                !extractJsonNumber(obj, "lat", lat) ||
                !extractJsonNumber(obj, "lon", lon)) {
                continue;
            }

            StationObs obs;
            obs.stationId = "ITMN_" + std::to_string(static_cast<int>(idD));
            obs.latDeg = lat;
            obs.lonDeg = lon;
            extractJsonNumber(obj, "altitude", obs.elevationM);

            double tsD = 0.0;
            if (extractJsonNumber(obj, "ts", tsD) && tsD > 1e9) {
                obs.timestampSec = static_cast<int64_t>(tsD);
            }

            double v = 0.0;
            if (extractJsonNumber(obj, "temp", v) && v >= -50.0 && v <= 55.0) {
                obs.tempC = v;
            }
            if (extractJsonNumber(obj, "solar", v) && v >= 0.0 &&
                v <= 1600.0) {
                obs.solarWm2 = v;
            }
            if (extractJsonNumber(obj, "wind", v) && v >= 0.0 && v <= 250.0) {
                obs.windSpeedMs = v / 3.6; // km/h -> m/s
            }
            if (extractJsonNumber(obj, "wdir", v) && v >= 0.0 && v <= 360.0) {
                obs.windDirDeg = v;
            }
            if (extractJsonNumber(obj, "hum", v) && v >= 0.0 && v <= 100.0) {
                obs.humidityPct = v;
            }
            if (extractJsonNumber(obj, "press", v) && v >= 850.0 &&
                v <= 1100.0) {
                obs.pressureHpa = v;
            }

            if (obs.tempC.has_value() || obs.solarWm2.has_value() ||
                obs.windSpeedMs.has_value()) {
                out.push_back(std::move(obs));
            }
        }
        return !out.empty();
    }
};

// ============================================================================
// 9. Germany — DWD via BrightSky (Temp, Wind, Solar GHI + Hourly History)
// ============================================================================
class BrightSkyDwdProvider : public IStationProvider {
  public:
    std::string name() const override { return "DWD-BrightSky"; }
    GeoBounds bounds() const override { return {47.2, 55.1, 5.8, 15.1}; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::SolarGhi | VarMask::Wind |
               VarMask::Humidity | VarMask::Pressure | VarMask::Precip;
    }
    FetchMode fetchMode() const override { return FetchMode::StationCatalog; }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        // Representative German DWD stations (Alpine south to North Sea)
        static constexpr double kCoords[][2] = {
            {47.42, 10.98}, // Zugspitze / Garmisch
            {48.14, 11.58}, // Munich
            {48.78, 9.18},  // Stuttgart
            {49.45, 11.08}, // Nuremberg
            {50.11, 8.68},  // Frankfurt
            {50.94, 6.96},  // Cologne
            {51.05, 13.74}, // Dresden
            {51.34, 12.37}, // Leipzig
            {52.37, 9.74},  // Hanover
            {52.52, 13.40}, // Berlin
            {53.55, 9.99},  // Hamburg
            {54.32, 10.14}, // Kiel
        };
        return fetchPoints(kCoords, sizeof(kCoords) / sizeof(kCoords[0]),
                           cacheDir, out);
    }

    bool fetchViewport(const GeoBounds &vp, const std::string &cacheDir,
                       std::vector<StationObs> &out) override {
        out.clear();
        const double minLat = std::max(vp.minLat, bounds().minLat);
        const double maxLat = std::min(vp.maxLat, bounds().maxLat);
        const double minLon = std::max(vp.minLon, bounds().minLon);
        const double maxLon = std::min(vp.maxLon, bounds().maxLon);
        if (minLat > maxLat || minLon > maxLon) return false;

        double coords[9][2];
        int idx = 0;
        for (int iy = 0; iy < 3; ++iy) {
            const double lat = minLat + (maxLat - minLat) * (iy / 2.0);
            for (int ix = 0; ix < 3; ++ix) {
                const double lon = minLon + (maxLon - minLon) * (ix / 2.0);
                coords[idx][0] = lat;
                coords[idx][1] = lon;
                ++idx;
            }
        }
        return fetchPoints(coords, 9, cacheDir, out);
    }

  private:
    bool fetchPoints(const double coords[][2], size_t count,
                     const std::string &cacheDir,
                     std::vector<StationObs> &out) {
        const fs::path baseDir =
            cacheDir.empty() ? fs::path(".cache/data") : fs::path(cacheDir);
        const fs::path dir = baseDir / "europe" / "brightsky";

        std::mutex resMutex;
        std::unordered_map<std::string, StationObs> dedup;
        std::atomic<size_t> nextIdx{0};

        const size_t nThreads = std::min<size_t>(4, count);
        std::vector<std::thread> workers;
        workers.reserve(nThreads);

        for (size_t t = 0; t < nThreads; ++t) {
            workers.emplace_back([&]() {
                while (true) {
                    const size_t i =
                        nextIdx.fetch_add(1, std::memory_order_relaxed);
                    if (i >= count) break;

                    char url[256], key[64];
                    std::snprintf(url, sizeof(url),
                                  "https://api.brightsky.dev/current_weather?"
                                  "lat=%.2f&lon=%.2f",
                                  coords[i][0], coords[i][1]);
                    std::snprintf(key, sizeof(key), "bs_%.2f_%.2f.json",
                                  coords[i][0], coords[i][1]);

                    std::string body;
                    if (!fetchCachedFile(dir / key, url, kLiveTtlSeconds, body,
                                         12L)) {
                        continue;
                    }

                    const size_t wk = body.find("\"weather\"");
                    if (wk == std::string::npos) continue;
                    const size_t w0 = body.find('{', wk);
                    const size_t w1 =
                        (w0 != std::string::npos)
                            ? findMatchingBracket(body, w0, '{', '}')
                            : std::string::npos;
                    if (w0 == std::string::npos || w1 == std::string::npos) {
                        continue;
                    }
                    const std::string wObj = body.substr(w0, w1 - w0 + 1);

                    double srcIdD = 0.0;
                    if (!extractJsonNumber(wObj, "source_id", srcIdD)) continue;

                    // Extract station coords/elevation from "sources":[{...}]
                    double lat = coords[i][0], lon = coords[i][1], elev = 0.0;
                    if (const size_t sk = body.find("\"sources\"");
                        sk != std::string::npos) {
                        const size_t s0 = body.find('{', sk);
                        const size_t s1 =
                            (s0 != std::string::npos)
                                ? findMatchingBracket(body, s0, '{', '}')
                                : std::string::npos;
                        if (s0 != std::string::npos &&
                            s1 != std::string::npos) {
                            const std::string sObj =
                                body.substr(s0, s1 - s0 + 1);
                            extractJsonNumber(sObj, "lat", lat);
                            extractJsonNumber(sObj, "lon", lon);
                            extractJsonNumber(sObj, "height", elev);
                        }
                    }

                    StationObs obs;
                    obs.stationId =
                        "DWD_" + std::to_string(static_cast<int>(srcIdD));
                    obs.latDeg = lat;
                    obs.lonDeg = lon;
                    obs.elevationM = elev;

                    std::string tsStr;
                    if (extractJsonString(wObj, "timestamp", tsStr)) {
                        parseIsoUtcTimestamp(tsStr, obs.timestampSec);
                    }

                    double v = 0.0;
                    if (extractJsonNumber(wObj, "temperature", v) &&
                        v >= -60.0 && v <= 55.0) {
                        obs.tempC = v;
                    }
                    // BrightSky solar_60 is hour-ending kWh/m2 over 3600s -> normalize with -1800s midpoint shift
                    if (extractJsonNumber(wObj, "solar_60", v)) {
                        double wm2 = 0.0;
                        int64_t midTs = obs.timestampSec;
                        if (normalizeSolarWm2(v, SolarUnit::KwhM2, 3600,
                                              obs.timestampSec, wm2, midTs)) {
                            obs.solarWm2 = wm2;
                            obs.solarTimestampSec = midTs;
                        }
                    }
                    // BrightSky wind_speed_10 is in km/h -> / 3.6 = m/s
                    if (extractJsonNumber(wObj, "wind_speed_10", v) &&
                        v >= 0.0 && v <= 300.0) {
                        obs.windSpeedMs = v / 3.6;
                    }
                    if (extractJsonNumber(wObj, "wind_direction_10", v) &&
                        v >= 0.0 && v <= 360.0) {
                        obs.windDirDeg = v;
                    }
                    if (extractJsonNumber(wObj, "relative_humidity", v) &&
                        v >= 0.0 && v <= 100.0) {
                        obs.humidityPct = v;
                    }
                    if (extractJsonNumber(wObj, "pressure_msl", v) &&
                        v >= 850.0 && v <= 1100.0) {
                        obs.pressureHpa = v;
                    }

                    if (obs.tempC.has_value() || obs.solarWm2.has_value() ||
                        obs.windSpeedMs.has_value()) {
                        std::lock_guard<std::mutex> lk(resMutex);
                        dedup[obs.stationId] = std::move(obs);
                    }
                }
            });
        }
        for (auto &w : workers) {
            if (w.joinable()) w.join();
        }

        out.reserve(dedup.size());
        for (auto &kv : dedup) out.push_back(std::move(kv.second));
        return !out.empty();
    }
};

} // namespace

std::shared_ptr<IStationProvider> makeMetarProvider() {
    return std::make_shared<MetarProvider>();
}

std::shared_ptr<IStationProvider> makeNoaaNdbcProvider() {
    return std::make_shared<NoaaNdbcProvider>();
}

std::shared_ptr<IStationProvider> makeNoaaGhcnhProvider() {
    return std::make_shared<NoaaGhcnhProvider>();
}

std::shared_ptr<IStationProvider> makeGeoSphereTawesProvider() {
    return std::make_shared<GeoSphereTawesProvider>();
}

std::shared_ptr<IStationProvider> makeMeteoSwissProvider() {
    return std::make_shared<MeteoSwissProvider>();
}

std::shared_ptr<IStationProvider> makeFvgProtezioneCivileProvider() {
    return std::make_shared<FvgProtezioneCivileProvider>();
}

std::shared_ptr<IStationProvider> makeArsoSloveniaProvider() {
    return std::make_shared<ArsoSloveniaProvider>();
}

std::shared_ptr<IStationProvider> makeItaliaMeteoNetworkProvider() {
    return std::make_shared<ItaliaMeteoNetworkProvider>();
}

std::shared_ptr<IStationProvider> makeBrightSkyDwdProvider() {
    return std::make_shared<BrightSkyDwdProvider>();
}

std::shared_ptr<StationProviderPool> createDefaultStationPool() {
    auto pool = std::make_shared<StationProviderPool>(0.5);
    // Global backbone
    pool->addProvider(makeMetarProvider());
    pool->addProvider(makeNoaaNdbcProvider());
    pool->addProvider(makeNoaaGhcnhProvider());
    // Europe Tier-1 free open-data national/regional networks
    pool->addProvider(makeGeoSphereTawesProvider());
    pool->addProvider(makeMeteoSwissProvider());
    pool->addProvider(makeFvgProtezioneCivileProvider());
    pool->addProvider(makeArsoSloveniaProvider());
    pool->addProvider(makeItaliaMeteoNetworkProvider());
    pool->addProvider(makeBrightSkyDwdProvider());
    // Pan-European / Nordic / Iberian zero-auth providers
    // (SensorCommunityGlobalBulkProvider in registerSolarAndDenseProviders covers Sensor.Community)
    pool->addProvider(makeSmhiProvider());
    pool->addProvider(makeIpmaProvider());
    // Extra zero-auth European & Global/NA/APAC/LATAM official providers
    registerExtraEuProviders(*pool);
    registerExtraGlobalProviders(*pool);
    // NOAA MADIS Public1 NetCDF-3, IEM Mega-Providers & ECCC SWOB, Solar & Dense networks
    registerMadisProviders(*pool);
    registerIemMegaProviders(*pool);
    registerSolarAndDenseProviders(*pool);
    // Ocean/Maritime (NOAA OSMC, Irish Marine IWB), CWOP/APRS-IS & 100k Global Expansion
    registerOceanAndCwopProviders(*pool);
    registerExtra100kProviders(*pool);
    // Config-driven zero-auth regional & solar providers
    loadConfiguredProviders("assets/providers.json", *pool);
    return pool;
}
