#include "synop_dataset.hpp"

#include <curl/curl.h>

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

constexpr const char *kUserAgent = "EarthMeteoViewer/0.1 (SDL3-GPU)";
constexpr int kLiveTtlSeconds = 15 * 60;      // 15 minutes
constexpr int kMetadataTtlSeconds = 24 * 3600; // 24 hours

constexpr const char *kTawesMetaUrl =
    "https://dataset.api.hub.geosphere.at/v1/station/current/tawes-v1-10min/metadata";
constexpr const char *kSwissMetNetUrl =
    "https://data.geo.admin.ch/ch.meteoschweiz.messwerte-lufttemperatur-10min/"
    "ch.meteoschweiz.messwerte-lufttemperatur-10min_en.csv";
constexpr const char *kNdbcUrl =
    "https://www.ndbc.noaa.gov/data/latest_obs/latest_obs.txt";

void ensureCurlGlobalInit() {
    static std::once_flag initFlag;
    std::call_once(initFlag, []() { curl_global_init(CURL_GLOBAL_DEFAULT); });
}

CURL *threadLocalCurl() {
    thread_local struct CurlGuard {
        CURL *handle{nullptr};
        CurlGuard() { handle = curl_easy_init(); }
        ~CurlGuard() {
            if (handle) curl_easy_cleanup(handle);
        }
    } guard;
    return guard.handle;
}

size_t curlWriteStringCallback(void *ptr, size_t size, size_t nmemb,
                               void *userdata) {
    const size_t total = size * nmemb;
    auto *out = static_cast<std::string *>(userdata);
    out->append(static_cast<const char *>(ptr), total);
    return total;
}

bool httpGetRaw(const std::string &url, std::string &outBody,
                long timeoutSec = 20L) {
    ensureCurlGlobalInit();
    CURL *curl = threadLocalCurl();
    if (!curl) return false;

    outBody.clear();
    curl_easy_reset(curl);
    curl_easy_setopt(curl, CURLOPT_URL, url.c_str());
    curl_easy_setopt(curl, CURLOPT_USERAGENT, kUserAgent);
    curl_easy_setopt(curl, CURLOPT_FOLLOWLOCATION, 1L);
    curl_easy_setopt(curl, CURLOPT_CONNECTTIMEOUT, 8L);
    curl_easy_setopt(curl, CURLOPT_TIMEOUT, timeoutSec);
    curl_easy_setopt(curl, CURLOPT_ACCEPT_ENCODING, "");
    curl_easy_setopt(curl, CURLOPT_WRITEFUNCTION, curlWriteStringCallback);
    curl_easy_setopt(curl, CURLOPT_WRITEDATA, &outBody);
    curl_easy_setopt(curl, CURLOPT_NOSIGNAL, 1L);

    const CURLcode res = curl_easy_perform(curl);
    long httpCode = 0;
    curl_easy_getinfo(curl, CURLINFO_RESPONSE_CODE, &httpCode);
    return (res == CURLE_OK) && (httpCode >= 200 && httpCode < 300) &&
           !outBody.empty();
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
                     long timeoutSec = 20L) {
    std::error_code ec;
    const bool exists = fs::is_regular_file(cachePath, ec) && !ec;
    if (exists && ttlSeconds > 0) {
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

    if (httpGetRaw(url, outBody, timeoutSec)) {
        writeFileStringAtomic(cachePath, outBody);
        return true;
    }

    if (exists && readFileString(cachePath, outBody)) {
        return true;
    }
    return false;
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
    if (t.empty() || t == "MM" || t == "M" || t == "-" || t == "null" ||
        t == "NaN") {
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

bool parseIsoUtcTimestamp(const std::string &raw, int64_t &outSec) {
    const std::string s = trimCopy(raw);
    if (s.size() < 16) return false;
    int y = 0, mo = 0, d = 0, hh = 0, mm = 0, ss = 0;
    const int matched =
        std::sscanf(s.c_str(), "%d-%d-%d%*1[T ]%d:%d:%d", &y, &mo, &d, &hh,
                    &mm, &ss);
    if (matched < 5) return false;
    if (mo < 1 || mo > 12 || d < 1 || d > 31 || hh < 0 || hh > 23 || mm < 0 ||
        mm > 59 || ss < 0 || ss > 60) {
        return false;
    }
    const int64_t days =
        daysFromCivil(y, static_cast<unsigned>(mo), static_cast<unsigned>(d));
    outSec = days * 86400 + static_cast<int64_t>(hh) * 3600 +
             static_cast<int64_t>(mm) * 60 + static_cast<int64_t>(ss);
    return true;
}

// Lightweight JSON helpers for GeoSphere Austria TAWES responses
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
                       std::string &outVal) {
    const std::string pat = "\"" + key + "\"";
    size_t pos = obj.find(pat);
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
                       double &outVal) {
    const std::string pat = "\"" + key + "\"";
    size_t pos = obj.find(pat);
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
                     bool &outVal) {
    const std::string pat = "\"" + key + "\"";
    size_t pos = obj.find(pat);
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

struct TawesStationMeta {
    std::string id;
    double lat{0.0};
    double lon{0.0};
    double altitude{0.0};
    bool active{false};
};

bool loadTawesMetadata(const fs::path &synopDir,
                       std::unordered_map<std::string, TawesStationMeta> &out) {
    std::string body;
    if (!fetchCachedFile(synopDir / "tawes_metadata.json", kTawesMetaUrl,
                         kMetadataTtlSeconds, body, 15L)) {
        return false;
    }

    const size_t stKey = body.find("\"stations\"");
    if (stKey == std::string::npos) return false;
    const size_t arrStart = body.find('[', stKey);
    if (arrStart == std::string::npos) return false;
    const size_t arrEnd = findMatchingBracket(body, arrStart, '[', ']');
    if (arrEnd == std::string::npos) return false;

    out.clear();
    size_t pos = arrStart + 1;
    while (pos < arrEnd) {
        const size_t objStart = body.find('{', pos);
        if (objStart == std::string::npos || objStart >= arrEnd) break;
        const size_t objEnd = findMatchingBracket(body, objStart, '{', '}');
        if (objEnd == std::string::npos || objEnd > arrEnd) break;

        const std::string obj = body.substr(objStart, objEnd - objStart + 1);
        TawesStationMeta m;
        if (extractJsonString(obj, "id", m.id) &&
            extractJsonNumber(obj, "lat", m.lat) &&
            extractJsonNumber(obj, "lon", m.lon)) {
            extractJsonNumber(obj, "altitude", m.altitude);
            if (!extractJsonBool(obj, "is_active", m.active)) {
                m.active = true;
            }
            if (m.active && !m.id.empty()) {
                out[m.id] = std::move(m);
            }
        }
        pos = objEnd + 1;
    }
    return !out.empty();
}

void parseStringArray(const std::string &json, size_t arrStart, size_t arrEnd,
                      std::vector<std::string> &out);
void parseNullableDoubleArray(const std::string &json, size_t arrStart,
                              size_t arrEnd, std::vector<double> &out,
                              std::vector<bool> &valid);

void fetchTawesLive(const fs::path &synopDir, std::vector<DataPoint> &out) {
    std::unordered_map<std::string, TawesStationMeta> meta;
    if (!loadTawesMetadata(synopDir, meta)) return;

    std::vector<std::string> ids;
    ids.reserve(meta.size());
    for (const auto &kv : meta) {
        ids.push_back(kv.first);
    }
    std::sort(ids.begin(), ids.end());

    constexpr size_t kBatchSize = 120;
    size_t batchIdx = 0;
    for (size_t start = 0; start < ids.size(); start += kBatchSize, ++batchIdx) {
        const size_t end = std::min(start + kBatchSize, ids.size());
        std::string idList;
        for (size_t i = start; i < end; ++i) {
            if (i > start) idList.push_back(',');
            idList += ids[i];
        }

        const std::string url =
            "https://dataset.api.hub.geosphere.at/v1/station/current/"
            "tawes-v1-10min?parameters=TL&station_ids=" +
            idList;
        const fs::path cachePath =
            synopDir / ("tawes_batch_" + std::to_string(batchIdx) + ".json");

        std::string body;
        if (!fetchCachedFile(cachePath, url, kLiveTtlSeconds, body, 15L)) {
            continue;
        }

        // Parse top-level timestamps array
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
                batchTs.reserve(tsStrs.size());
                for (const auto &s : tsStrs) {
                    int64_t t = 0;
                    parseIsoUtcTimestamp(s, t);
                    batchTs.push_back(t);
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
            const size_t fStart = body.find('{', pos);
            if (fStart == std::string::npos || fStart >= arrEnd) break;
            const size_t fEnd = findMatchingBracket(body, fStart, '{', '}');
            if (fEnd == std::string::npos || fEnd > arrEnd) break;

            const std::string feat = body.substr(fStart, fEnd - fStart + 1);
            pos = fEnd + 1;

            std::string stId;
            if (!extractJsonString(feat, "station", stId)) continue;

            // Extract latest non-null entry in TL.data[...]
            const size_t tlPos = feat.find("\"TL\"");
            if (tlPos == std::string::npos) continue;
            const size_t dataPos = feat.find("\"data\"", tlPos);
            if (dataPos == std::string::npos) continue;
            const size_t dArrStart = feat.find('[', dataPos);
            const size_t dArrEnd =
                (dArrStart != std::string::npos)
                    ? findMatchingBracket(feat, dArrStart, '[', ']')
                    : std::string::npos;
            if (dArrStart == std::string::npos ||
                dArrEnd == std::string::npos) {
                continue;
            }

            std::vector<double> vals;
            std::vector<bool> valValid;
            parseNullableDoubleArray(feat, dArrStart, dArrEnd, vals, valValid);

            double tempC = 0.0;
            int64_t tsSec = 0;
            bool foundVal = false;
            for (size_t k = vals.size(); k-- > 0;) {
                if (valValid[k] && vals[k] >= -100.0 && vals[k] <= 70.0) {
                    tempC = vals[k];
                    tsSec = (k < batchTs.size()) ? batchTs[k] : 0;
                    foundVal = true;
                    break;
                }
            }
            if (!foundVal) continue;

            auto it = meta.find(stId);
            if (it == meta.end()) continue;

            DataPoint dp;
            dp.stationId = "TAWES_" + stId;
            dp.latDeg = it->second.lat;
            dp.lonDeg = it->second.lon;
            dp.elevationM = it->second.altitude;
            dp.value = tempC;
            dp.timestampSec = tsSec;
            out.push_back(std::move(dp));
        }
    }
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

void fetchSwissMetNetLive(const fs::path &synopDir,
                          std::vector<DataPoint> &out) {
    std::string body;
    if (!fetchCachedFile(synopDir / "swissmetnet.csv", kSwissMetNetUrl,
                         kLiveTtlSeconds, body, 15L)) {
        return;
    }

    int idxAbbr = -1;
    int idxTemp = -1;
    int idxDate = -1;
    int idxElev = -1;
    int idxLat = -1;
    int idxLon = -1;
    bool headerFound = false;

    std::vector<std::string> cols;
    cols.reserve(16);

    size_t pos = 0;
    const size_t n = body.size();
    while (pos < n) {
        size_t eol = body.find('\n', pos);
        if (eol == std::string::npos) eol = n;
        const std::string line = body.substr(pos, eol - pos);
        pos = (eol < n) ? (eol + 1) : n;
        if (line.empty()) continue;

        splitDelimitedLine(line, ';', cols);
        if (!headerFound) {
            for (size_t i = 0; i < cols.size(); ++i) {
                const std::string k = toLowerCopy(trimCopy(cols[i]));
                if (k == "abbr." || k == "abbr") idxAbbr = static_cast<int>(i);
                else if (k.find("temperature") != std::string::npos)
                    idxTemp = static_cast<int>(i);
                else if (k.find("measurement date") != std::string::npos)
                    idxDate = static_cast<int>(i);
                else if (k.find("measurement height") != std::string::npos)
                    idxElev = static_cast<int>(i);
                else if (k == "latitude") idxLat = static_cast<int>(i);
                else if (k == "longitude") idxLon = static_cast<int>(i);
            }
            if (idxAbbr >= 0 && idxTemp >= 0 && idxLat >= 0 && idxLon >= 0) {
                headerFound = true;
            }
            continue;
        }

        const int maxReq = std::max({idxAbbr, idxTemp, idxLat, idxLon});
        if (static_cast<int>(cols.size()) <= maxReq) continue;

        const std::string abbr = trimCopy(cols[idxAbbr]);
        if (abbr.empty()) continue;

        double tempC = 0.0, lat = 0.0, lon = 0.0;
        if (!parseDoubleStrict(cols[idxTemp], tempC)) continue;
        if (!parseDoubleStrict(cols[idxLat], lat)) continue;
        if (!parseDoubleStrict(cols[idxLon], lon)) continue;
        if (tempC < -100.0 || tempC > 70.0) continue;
        if (lat < -90.0 || lat > 90.0 || lon < -180.0 || lon > 180.0) continue;

        double elevM = 0.0;
        if (idxElev >= 0 && static_cast<int>(cols.size()) > idxElev) {
            parseDoubleStrict(cols[idxElev], elevM);
        }

        int64_t tsSec = 0;
        if (idxDate >= 0 && static_cast<int>(cols.size()) > idxDate) {
            parseIsoUtcTimestamp(cols[idxDate], tsSec);
        }

        DataPoint dp;
        dp.stationId = "SMN_" + abbr;
        dp.latDeg = lat;
        dp.lonDeg = lon;
        dp.elevationM = elevM;
        dp.value = tempC;
        dp.timestampSec = tsSec;
        out.push_back(std::move(dp));
    }
}

void fetchNdbcLive(const fs::path &synopDir, std::vector<DataPoint> &out) {
    std::string body;
    if (!fetchCachedFile(synopDir / "ndbc_latest_obs.txt", kNdbcUrl,
                         kLiveTtlSeconds, body, 20L)) {
        return;
    }

    int idxStn = 0;
    int idxLat = 1;
    int idxLon = 2;
    int idxYr = 3;
    int idxMo = 4;
    int idxDy = 5;
    int idxHr = 6;
    int idxMn = 7;
    int idxAtmp = 17;

    std::istringstream iss(body);
    std::string line;
    bool headerParsed = false;

    while (std::getline(iss, line)) {
        if (line.empty()) continue;
        if (line[0] == '#') {
            if (!headerParsed && line.find("STN") != std::string::npos) {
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
                    else if (tok == "ATMP") idxAtmp = col;
                    ++col;
                }
                headerParsed = true;
            }
            continue;
        }

        std::istringstream lss(line);
        std::vector<std::string> toks;
        std::string tok;
        while (lss >> tok) {
            toks.push_back(std::move(tok));
        }

        const int maxReq = std::max({idxStn, idxLat, idxLon, idxAtmp, idxMn});
        if (static_cast<int>(toks.size()) <= maxReq) continue;

        double lat = 0.0, lon = 0.0, tempC = 0.0;
        if (!parseDoubleStrict(toks[idxLat], lat)) continue;
        if (!parseDoubleStrict(toks[idxLon], lon)) continue;
        if (!parseDoubleStrict(toks[idxAtmp], tempC)) continue;
        if (lat < -90.0 || lat > 90.0 || lon < -180.0 || lon > 180.0) continue;
        if (tempC < -100.0 || tempC > 70.0) continue;

        const int yr = std::atoi(toks[idxYr].c_str());
        const int mo = std::atoi(toks[idxMo].c_str());
        const int dy = std::atoi(toks[idxDy].c_str());
        const int hr = std::atoi(toks[idxHr].c_str());
        const int mn = std::atoi(toks[idxMn].c_str());

        int64_t tsSec = 0;
        if (yr >= 2000 && mo >= 1 && mo <= 12 && dy >= 1 && dy <= 31 &&
            hr >= 0 && hr <= 23 && mn >= 0 && mn <= 59) {
            tsSec = daysFromCivil(yr, static_cast<unsigned>(mo),
                                  static_cast<unsigned>(dy)) *
                        86400 +
                    static_cast<int64_t>(hr) * 3600 +
                    static_cast<int64_t>(mn) * 60;
        }

        DataPoint dp;
        dp.stationId = "NDBC_" + toks[idxStn];
        dp.latDeg = lat;
        dp.lonDeg = lon;
        dp.elevationM = 0.0;
        dp.value = tempC;
        dp.timestampSec = tsSec;
        out.push_back(std::move(dp));
    }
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

} // namespace

SynopTempDataset::SynopTempDataset() {
    cfg_.id = "synop_temp";
    cfg_.name = "SYNOP / Alpine Air Temperature";
    cfg_.unit = "°C";
    cfg_.minVal = -30.0;
    cfg_.maxVal = 45.0;
    cfg_.uncertaintyFadeScale = 5.0;
    cfg_.useElevationPrior = true;
    cfg_.priorLapsePerKm = -6.5;
    cfg_.priorLapseStdPerKm = 4.0;
    cfg_.useLatitudeBaseline = true;
}

bool SynopTempDataset::fetchOrUpdate(const std::string &cacheDir) {
    const fs::path baseDir =
        cacheDir.empty() ? fs::path(".cache/data") : fs::path(cacheDir);
    const fs::path synopDir = baseDir / "synop";

    std::vector<DataPoint> tawesPts;
    std::vector<DataPoint> smnPts;
    std::vector<DataPoint> ndbcPts;

    std::thread t1([&]() { fetchTawesLive(synopDir, tawesPts); });
    std::thread t2([&]() { fetchSwissMetNetLive(synopDir, smnPts); });
    std::thread t3([&]() { fetchNdbcLive(synopDir, ndbcPts); });

    t1.join();
    t2.join();
    t3.join();

    points_.clear();
    points_.reserve(tawesPts.size() + smnPts.size() + ndbcPts.size());
    points_.insert(points_.end(), std::make_move_iterator(tawesPts.begin()),
                   std::make_move_iterator(tawesPts.end()));
    points_.insert(points_.end(), std::make_move_iterator(smnPts.begin()),
                   std::make_move_iterator(smnPts.end()));
    points_.insert(points_.end(), std::make_move_iterator(ndbcPts.begin()),
                   std::make_move_iterator(ndbcPts.end()));

    std::vector<std::string> parts;
    if (!tawesPts.empty()) {
        parts.push_back(std::to_string(tawesPts.size()) + " TAWES");
    }
    if (!smnPts.empty()) {
        parts.push_back(std::to_string(smnPts.size()) + " SwissMetNet");
    }
    if (!ndbcPts.empty()) {
        parts.push_back(std::to_string(ndbcPts.size()) + " NDBC");
    }
    sourceSummary_.clear();
    for (size_t i = 0; i < parts.size(); ++i) {
        if (i > 0) sourceSummary_ += " + ";
        sourceSummary_ += parts[i];
    }

    return !points_.empty();
}

bool SynopTempDataset::fetchStationHistory(
    const std::vector<std::string> &stationIds, int64_t startUtc,
    int64_t endUtc, const std::string &cacheDir,
    std::vector<DataPoint> &outHistory,
    std::function<void(float)> progressCb) {
    outHistory.clear();
    if (stationIds.empty() || endUtc < startUtc) return false;

    const fs::path baseDir =
        cacheDir.empty() ? fs::path(".cache/data") : fs::path(cacheDir);
    const fs::path synopDir = baseDir / "synop";
    const fs::path histDir = baseDir / "synop_hist";

    std::unordered_map<std::string, TawesStationMeta> meta;
    loadTawesMetadata(synopDir, meta);

    const std::string startStr = formatUtcIsoMinute(startUtc);
    const std::string endStr = formatUtcIsoMinute(endUtc);

    const int64_t nowSec = std::chrono::duration_cast<std::chrono::seconds>(
                               std::chrono::system_clock::now()
                                   .time_since_epoch())
                               .count();
    const int ttlSeconds = (endUtc < nowSec - 86400) ? (7 * 86400) : (15 * 60);

    for (size_t i = 0; i < stationIds.size(); ++i) {
        const std::string &sid = stationIds[i];
        if (sid.rfind("TAWES_", 0) == 0) {
            const std::string rawId = sid.substr(6);
            const auto metaIt = meta.find(rawId);
            if (metaIt != meta.end()) {
                const std::string url =
                    "https://dataset.api.hub.geosphere.at/v1/station/"
                    "historical/tawes-v1-10min?parameters=TL&start=" +
                    startStr + "&end=" + endStr + "&station_ids=" + rawId;
                const fs::path cachePath =
                    histDir / ("tawes_" + rawId + "_" +
                               std::to_string(startUtc) + "_" +
                               std::to_string(endUtc) + ".json");

                std::string body;
                if (fetchCachedFile(cachePath, url, ttlSeconds, body, 25L)) {
                    std::vector<std::string> tsList;
                    if (const size_t tsKey = body.find("\"timestamps\"");
                        tsKey != std::string::npos) {
                        const size_t a0 = body.find('[', tsKey);
                        const size_t a1 =
                            (a0 != std::string::npos)
                                ? findMatchingBracket(body, a0, '[', ']')
                                : std::string::npos;
                        if (a0 != std::string::npos &&
                            a1 != std::string::npos) {
                            parseStringArray(body, a0, a1, tsList);
                        }
                    }

                    std::vector<double> vals;
                    std::vector<bool> valValid;
                    if (const size_t tlKey = body.find("\"TL\"");
                        tlKey != std::string::npos) {
                        const size_t dKey = body.find("\"data\"", tlKey);
                        const size_t a0 =
                            (dKey != std::string::npos) ? body.find('[', dKey)
                                                        : std::string::npos;
                        const size_t a1 =
                            (a0 != std::string::npos)
                                ? findMatchingBracket(body, a0, '[', ']')
                                : std::string::npos;
                        if (a0 != std::string::npos &&
                            a1 != std::string::npos) {
                            parseNullableDoubleArray(body, a0, a1, vals,
                                                     valValid);
                        }
                    }

                    const size_t cnt = std::min(tsList.size(), vals.size());
                    for (size_t k = 0; k < cnt; ++k) {
                        if (!valValid[k]) continue;
                        if (vals[k] < -100.0 || vals[k] > 70.0) continue;
                        int64_t tsSec = 0;
                        if (!parseIsoUtcTimestamp(tsList[k], tsSec)) continue;
                        if (tsSec < startUtc || tsSec > endUtc) continue;

                        DataPoint dp;
                        dp.stationId = sid;
                        dp.latDeg = metaIt->second.lat;
                        dp.lonDeg = metaIt->second.lon;
                        dp.elevationM = metaIt->second.altitude;
                        dp.value = vals[k];
                        dp.timestampSec = tsSec;
                        outHistory.push_back(std::move(dp));
                    }
                }
            }
        }

        if (progressCb) {
            progressCb(static_cast<float>(i + 1) /
                       static_cast<float>(stationIds.size()));
        }
    }

    std::sort(outHistory.begin(), outHistory.end(),
              [](const DataPoint &a, const DataPoint &b) {
                  if (a.timestampSec != b.timestampSec) {
                      return a.timestampSec < b.timestampSec;
                  }
                  return a.stationId < b.stationId;
              });

    return !outHistory.empty();
}
