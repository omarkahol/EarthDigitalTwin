#include "dataset.hpp"

#include <curl/curl.h>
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
#include <string>
#include <unordered_map>
#include <vector>

namespace fs = std::filesystem;

namespace {

constexpr const char *kUserAgent = "EarthMeteoViewer/0.1 (SDL3-GPU)";
constexpr const char *kMetarUrl =
    "https://aviationweather.gov/data/cache/metars.cache.csv.gz";
constexpr int kMetarTtlSeconds = 15 * 60; // 15 minutes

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
    curl_easy_setopt(curl, CURLOPT_CONNECTTIMEOUT, 10L);
    curl_easy_setopt(curl, CURLOPT_TIMEOUT, timeoutSec);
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

bool isFileFresh(const fs::path &path, int ttlSeconds, bool &existsOut) {
    std::error_code ec;
    existsOut = fs::is_regular_file(path, ec) && !ec;
    if (!existsOut || ttlSeconds <= 0) return false;
    const auto mtime = fs::last_write_time(path, ec);
    if (ec) return false;
    const auto now = fs::file_time_type::clock::now();
    const auto ageSec =
        std::chrono::duration_cast<std::chrono::seconds>(now - mtime).count();
    return ageSec >= 0 && ageSec < ttlSeconds;
}

bool gunzipBuffer(const std::string &compressed, std::string &outDecompressed) {
    if (compressed.size() < 2) return false;
    const auto b0 = static_cast<unsigned char>(compressed[0]);
    const auto b1 = static_cast<unsigned char>(compressed[1]);
    if (b0 != 0x1fu || b1 != 0x8bu) {
        // Not gzip-compressed; treat as plain text
        outDecompressed = compressed;
        return true;
    }

    z_stream zs{};
    zs.next_in =
        reinterpret_cast<Bytef *>(const_cast<char *>(compressed.data()));
    zs.avail_in = static_cast<uInt>(compressed.size());

    if (inflateInit2(&zs, 16 + MAX_WBITS) != Z_OK) {
        return false;
    }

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
        const size_t have = sizeof(chunk) - zs.avail_out;
        outDecompressed.append(chunk, have);

        // Handle concatenated multi-member gzip streams if present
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

// RFC 4180 CSV line parser (handles quoted commas and escaped "" quotes)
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
    if (t.empty() || t == "M" || t == "T" || t == "NaN" || t == "nan") {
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

// Howard Hinnant's civil-to-days algorithm (UTC, zero timezone/DST issues)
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

// Parses ISO-8601 UTC timestamps:
//   "2026-12-26T11:55:00Z"
//   "2026-12-26T11:55:00.000Z"
//   "2026-12-26 11:55:00"
//   "2026-12-26 11:55"
bool parseUtcTimestamp(const std::string &raw, int64_t &outSec) {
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

std::string sanitizeFilename(const std::string &s) {
    std::string out;
    out.reserve(s.size());
    for (char c : s) {
        if (std::isalnum(static_cast<unsigned char>(c)) || c == '_' ||
            c == '-') {
            out.push_back(c);
        } else {
            out.push_back('_');
        }
    }
    return out.empty() ? "_" : out;
}

bool parseIemCsv(const std::string &csvText,
                 const std::string &outputStationId, int64_t startUtc,
                 int64_t endUtc, std::vector<DataPoint> &outPoints) {
    size_t pos = 0;
    const size_t n = csvText.size();

    int idxStation = -1;
    int idxValid = -1;
    int idxLat = -1;
    int idxLon = -1;
    int idxElev = -1;
    int idxTmpc = -1;
    bool headerFound = false;

    std::vector<std::string> cols;
    cols.reserve(16);

    size_t added = 0;
    while (pos < n) {
        size_t eol = csvText.find('\n', pos);
        if (eol == std::string::npos) eol = n;
        std::string line = csvText.substr(pos, eol - pos);
        pos = (eol < n) ? (eol + 1) : n;

        if (line.empty() || line[0] == '#') continue;

        splitCsvLine(line, cols);
        if (!headerFound) {
            for (size_t i = 0; i < cols.size(); ++i) {
                const std::string key = toLowerCopy(trimCopy(cols[i]));
                if (key == "station") idxStation = static_cast<int>(i);
                else if (key == "valid") idxValid = static_cast<int>(i);
                else if (key == "lat" || key == "latitude")
                    idxLat = static_cast<int>(i);
                else if (key == "lon" || key == "longitude")
                    idxLon = static_cast<int>(i);
                else if (key == "elevation" || key == "elev")
                    idxElev = static_cast<int>(i);
                else if (key == "tmpc") idxTmpc = static_cast<int>(i);
            }
            if (idxValid >= 0 && idxTmpc >= 0) {
                headerFound = true;
            }
            continue;
        }

        const int maxRequired = std::max(idxValid, idxTmpc);
        if (static_cast<int>(cols.size()) <= maxRequired) continue;

        int64_t ts = 0;
        if (!parseUtcTimestamp(cols[idxValid], ts)) continue;
        if (ts < startUtc || ts > endUtc) continue;

        double tempC = 0.0;
        if (!parseDoubleStrict(cols[idxTmpc], tempC)) continue;
        if (tempC < -100.0 || tempC > 70.0) continue;

        double lat = 0.0;
        double lon = 0.0;
        double elev = 0.0;
        if (idxLat >= 0 && static_cast<int>(cols.size()) > idxLat) {
            parseDoubleStrict(cols[idxLat], lat);
        }
        if (idxLon >= 0 && static_cast<int>(cols.size()) > idxLon) {
            parseDoubleStrict(cols[idxLon], lon);
        }
        if (idxElev >= 0 && static_cast<int>(cols.size()) > idxElev) {
            parseDoubleStrict(cols[idxElev], elev);
        }

        DataPoint dp;
        if (!outputStationId.empty()) {
            dp.stationId = outputStationId;
        } else if (idxStation >= 0 &&
                   static_cast<int>(cols.size()) > idxStation) {
            dp.stationId = trimCopy(cols[idxStation]);
        }
        dp.latDeg = lat;
        dp.lonDeg = lon;
        dp.elevationM = elev;
        dp.value = tempC;
        dp.timestampSec = ts;
        outPoints.push_back(std::move(dp));
        ++added;
    }

    return added > 0;
}

bool fetchIemSingleStation(const std::string &queryStation,
                           const std::string &outputStationId, int y1, int m1,
                           int d1, int y2, int m2, int d2, int64_t startUtc,
                           int64_t endUtc, int ttlSeconds,
                           const fs::path &iemDir,
                           std::vector<DataPoint> &outPoints) {
    char dateTag[64];
    std::snprintf(dateTag, sizeof(dateTag), "%04d%02d%02d_%04d%02d%02d", y1, m1,
                  d1, y2, m2, d2);
    const fs::path cachePath =
        iemDir / (sanitizeFilename(queryStation) + "_" + dateTag + ".csv");

    std::string body;
    bool exists = false;
    const bool fresh = isFileFresh(cachePath, ttlSeconds, exists);
    if (fresh && readFileString(cachePath, body)) {
        return parseIemCsv(body, outputStationId, startUtc, endUtc, outPoints);
    }

    char urlBuf[512];
    std::snprintf(
        urlBuf, sizeof(urlBuf),
        "https://mesonet.agron.iastate.edu/cgi-bin/request/asos.py"
        "?station=%s&data=tmpc&year1=%d&month1=%d&day1=%d"
        "&year2=%d&month2=%d&day2=%d&tz=Etc%%2FUTC&format=onlycomma"
        "&latlon=yes&elev=yes&missing=empty&trace=empty&direct=no"
        "&report_type=3&report_type=4",
        queryStation.c_str(), y1, m1, d1, y2, m2, d2);

    if (httpGetRaw(urlBuf, body, 25L)) {
        writeFileStringAtomic(cachePath, body);
        return parseIemCsv(body, outputStationId, startUtc, endUtc, outPoints);
    }

    if (exists && readFileString(cachePath, body)) {
        return parseIemCsv(body, outputStationId, startUtc, endUtc, outPoints);
    }

    return false;
}

} // namespace

MetarTempDataset::MetarTempDataset() {
    cfg_.id = "metar_temp";
    cfg_.name = "METAR Air Temperature";
    cfg_.unit = "°C";
    cfg_.minVal = -30.0;
    cfg_.maxVal = 45.0;
    cfg_.uncertaintyFadeScale = 5.0;
    cfg_.useElevationPrior = true;
    cfg_.priorLapsePerKm = -6.5;
    cfg_.priorLapseStdPerKm = 4.0;
    cfg_.useLatitudeBaseline = true;
}

bool MetarTempDataset::fetchOrUpdate(const std::string &cacheDir) {
    const fs::path baseDir =
        cacheDir.empty() ? fs::path(".cache/data") : fs::path(cacheDir);
    const fs::path cachePath = baseDir / "metar" / "metars.cache.csv.gz";

    std::string rawBytes;
    bool exists = false;
    const bool fresh = isFileFresh(cachePath, kMetarTtlSeconds, exists);

    bool haveBytes = false;
    if (fresh) {
        haveBytes = readFileString(cachePath, rawBytes);
    }
    if (!haveBytes) {
        if (httpGetRaw(kMetarUrl, rawBytes, 25L)) {
            writeFileStringAtomic(cachePath, rawBytes);
            haveBytes = true;
        } else if (exists) {
            haveBytes = readFileString(cachePath, rawBytes);
        }
    }
    if (!haveBytes) return false;

    std::string csvText;
    if (!gunzipBuffer(rawBytes, csvText)) {
        return false;
    }

    // Dynamically locate header row & columns
    int idxStation = -1;
    int idxLat = -1;
    int idxLon = -1;
    int idxElev = -1;
    int idxTemp = -1;
    int idxTime = -1;
    bool headerFound = false;

    std::unordered_map<std::string, DataPoint> latestByStation;
    latestByStation.reserve(6000);

    std::vector<std::string> cols;
    cols.reserve(48);

    size_t pos = 0;
    const size_t n = csvText.size();
    while (pos < n) {
        size_t eol = csvText.find('\n', pos);
        if (eol == std::string::npos) eol = n;
        std::string line = csvText.substr(pos, eol - pos);
        pos = (eol < n) ? (eol + 1) : n;

        if (line.empty()) continue;

        splitCsvLine(line, cols);
        if (!headerFound) {
            int s = -1, la = -1, lo = -1, el = -1, te = -1, ti = -1;
            for (size_t i = 0; i < cols.size(); ++i) {
                const std::string key = toLowerCopy(trimCopy(cols[i]));
                if (key == "station_id") s = static_cast<int>(i);
                else if (key == "latitude") la = static_cast<int>(i);
                else if (key == "longitude") lo = static_cast<int>(i);
                else if (key == "elevation_m") el = static_cast<int>(i);
                else if (key == "temp_c") te = static_cast<int>(i);
                else if (key == "observation_time") ti = static_cast<int>(i);
            }
            if (s >= 0 && la >= 0 && lo >= 0 && te >= 0) {
                idxStation = s;
                idxLat = la;
                idxLon = lo;
                idxElev = el;
                idxTemp = te;
                idxTime = ti;
                headerFound = true;
            }
            continue;
        }

        const int maxReq = std::max({idxStation, idxLat, idxLon, idxTemp});
        if (static_cast<int>(cols.size()) <= maxReq) continue;

        const std::string stationId = trimCopy(cols[idxStation]);
        if (stationId.empty()) continue;

        double lat = 0.0, lon = 0.0, tempC = 0.0;
        if (!parseDoubleStrict(cols[idxLat], lat)) continue;
        if (!parseDoubleStrict(cols[idxLon], lon)) continue;
        if (!parseDoubleStrict(cols[idxTemp], tempC)) continue;

        if (lat < -90.0 || lat > 90.0 || lon < -180.0 || lon > 180.0) continue;
        if (tempC < -100.0 || tempC > 70.0) continue;

        double elevM = 0.0;
        if (idxElev >= 0 && static_cast<int>(cols.size()) > idxElev) {
            parseDoubleStrict(cols[idxElev], elevM);
        }

        int64_t tsSec = 0;
        if (idxTime >= 0 && static_cast<int>(cols.size()) > idxTime) {
            parseUtcTimestamp(cols[idxTime], tsSec);
        }

        DataPoint dp;
        dp.stationId = stationId;
        dp.latDeg = lat;
        dp.lonDeg = lon;
        dp.elevationM = elevM;
        dp.value = tempC;
        dp.timestampSec = tsSec;

        auto it = latestByStation.find(stationId);
        if (it == latestByStation.end() ||
            dp.timestampSec >= it->second.timestampSec) {
            latestByStation[stationId] = std::move(dp);
        }
    }

    if (latestByStation.empty()) return false;

    points_.clear();
    points_.reserve(latestByStation.size());
    for (auto &kv : latestByStation) {
        points_.push_back(std::move(kv.second));
    }
    return true;
}

bool MetarTempDataset::fetchStationHistory(
    const std::vector<std::string> &stationIds, int64_t startUtc,
    int64_t endUtc, const std::string &cacheDir,
    std::vector<DataPoint> &outHistory,
    std::function<void(float)> progressCb) {
    outHistory.clear();
    if (stationIds.empty() || endUtc < startUtc) return false;

    const fs::path baseDir =
        cacheDir.empty() ? fs::path(".cache/data") : fs::path(cacheDir);
    const fs::path iemDir = baseDir / "iem";

    int y1 = 0, m1 = 0, d1 = 0;
    int y2 = 0, m2 = 0, d2 = 0;
    unixToUtcDate(startUtc, y1, m1, d1);
    // Add 1 day to endUtc because IEM's (year2, month2, day2) is an exclusive
    // 00:00Z upper bound; we filter exact timestamps to [startUtc, endUtc].
    unixToUtcDate(endUtc + 86400, y2, m2, d2);

    const int64_t nowSec = std::chrono::duration_cast<std::chrono::seconds>(
                               std::chrono::system_clock::now()
                                   .time_since_epoch())
                               .count();
    const int ttlSeconds = (endUtc < nowSec - 86400) ? (7 * 86400) : (15 * 60);

    for (size_t i = 0; i < stationIds.size(); ++i) {
        const std::string id = trimCopy(stationIds[i]);
        if (!id.empty()) {
            bool ok = fetchIemSingleStation(id, id, y1, m1, d1, y2, m2, d2,
                                            startUtc, endUtc, ttlSeconds,
                                            iemDir, outHistory);
            // US ASOS stations on IEM often use 3-letter FAA IDs (e.g. JFK
            // instead of KJFK); automatically retry without leading 'K'.
            if (!ok && id.size() == 4 && (id[0] == 'K' || id[0] == 'k')) {
                fetchIemSingleStation(id.substr(1), id, y1, m1, d1, y2, m2, d2,
                                      startUtc, endUtc, ttlSeconds, iemDir,
                                      outHistory);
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
