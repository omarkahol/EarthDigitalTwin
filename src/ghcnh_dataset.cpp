#include "ghcnh_dataset.hpp"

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
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

namespace fs = std::filesystem;

namespace {

constexpr const char *kUserAgent = "EarthMeteoViewer/0.1 (SDL3-GPU)";
constexpr const char *kStationListUrl =
    "https://www.ncei.noaa.gov/oa/global-historical-climatology-network/"
    "hourly/doc/ghcnh-station-list.txt";
constexpr const char *kPsvByYearBaseUrl =
    "https://www.ncei.noaa.gov/oa/global-historical-climatology-network/"
    "hourly/access/by-year/";

constexpr int kCatalogTtlSeconds = 7 * 86400; // 7 days
constexpr int kLivePsvTtlSeconds = 2 * 3600;  // 2 hours
constexpr int kPastPsvTtlSeconds = 7 * 86400; // 7 days
constexpr size_t kMaxViewportStations = 48;
constexpr size_t kNumWorkerThreads = 8;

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

bool httpGetRaw(const std::string &url, std::string &outBody, long &httpCode,
                const char *byteRange = nullptr, long timeoutSec = 20L) {
    ensureCurlGlobalInit();
    CURL *curl = threadLocalCurl();
    if (!curl) return false;

    outBody.clear();
    httpCode = 0;
    curl_easy_reset(curl);
    curl_easy_setopt(curl, CURLOPT_URL, url.c_str());
    curl_easy_setopt(curl, CURLOPT_USERAGENT, kUserAgent);
    curl_easy_setopt(curl, CURLOPT_FOLLOWLOCATION, 1L);
    curl_easy_setopt(curl, CURLOPT_CONNECTTIMEOUT, 8L);
    curl_easy_setopt(curl, CURLOPT_TIMEOUT, timeoutSec);
    curl_easy_setopt(curl, CURLOPT_WRITEFUNCTION, curlWriteStringCallback);
    curl_easy_setopt(curl, CURLOPT_WRITEDATA, &outBody);
    curl_easy_setopt(curl, CURLOPT_NOSIGNAL, 1L);
    if (byteRange && *byteRange) {
        curl_easy_setopt(curl, CURLOPT_RANGE, byteRange);
    } else {
        curl_easy_setopt(curl, CURLOPT_ACCEPT_ENCODING, "");
    }

    const CURLcode res = curl_easy_perform(curl);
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
    if (t.empty() || t == "NaN" || t == "nan" || t == "null") return false;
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

int unixToUtcYear(int64_t unixSec) {
    int64_t days = unixSec / 86400;
    if (unixSec < 0 && (unixSec % 86400) != 0) --days;
    int y = 0, m = 0, d = 0;
    civilFromDays(days, y, m, d);
    return y;
}

int currentUtcYear() {
    const int64_t nowSec = std::chrono::duration_cast<std::chrono::seconds>(
                               std::chrono::system_clock::now()
                                   .time_since_epoch())
                               .count();
    return unixToUtcYear(nowSec);
}

// Heuristic priority for GHCNh station IDs so active modern networks (ICAO,
// WMO SYNOP, WBAN/ASOS) are probed ahead of legacy/retired archives.
int stationActivityPriority(const std::string &id) {
    if (id.size() < 4) return 0;
    const char net = id[2];
    const char sub = id[3];
    if (net == 'I' && sub == '0') return 5; // ICAO active
    if (net == 'W' && sub == '0') return 5; // WBAN / ASOS active
    if (net == 'M' && sub == '0') return 4; // WMO SYNOP active
    if (net == 'E' && sub == '0') return 3; // European national
    if (net == 'A' && sub == '0') return 2; // Regional / Alpine
    if (net == 'U' || sub == 'U') return 0; // Often historical archive
    return 1;
}

void splitPipeLine(const std::string &line, std::vector<std::string> &outCols,
                   size_t maxCols = 16) {
    outCols.clear();
    size_t start = 0;
    const size_t n = line.size();
    while (start <= n && outCols.size() < maxCols) {
        size_t bar = line.find('|', start);
        if (bar == std::string::npos) {
            std::string f = line.substr(start);
            if (!f.empty() && f.back() == '\r') f.pop_back();
            outCols.push_back(std::move(f));
            break;
        }
        outCols.push_back(line.substr(start, bar - start));
        start = bar + 1;
    }
}

// NOAA GHCNh temperature_Quality_Code filter: reject suspect/erroneous codes
// (e.g. '3'/'7' = erroneous, '2'/'6' = suspect, letter flags = failed QC).
bool isGoodTempQualityCode(const std::string &rawQc) {
    const std::string qc = trimCopy(rawQc);
    if (qc.empty()) return true;
    const char c = static_cast<char>(
        std::toupper(static_cast<unsigned char>(qc[0])));
    // Standard GHCNh passing/unchecked codes: 0, 1, 4, 5, 9, C, I, M, P, U
    if (c == '0' || c == '1' || c == '4' || c == '5' || c == '9' ||
        c == 'C' || c == 'I' || c == 'M' || c == 'P' || c == 'U') {
        return true;
    }
    return false;
}

bool parseTailLatestTemp(const std::string &tailData,
                         const std::string &stationId, double fallbackLat,
                         double fallbackLon, double fallbackElev,
                         int64_t minAllowedTimestampSec,
                         DataPoint &outPoint) {
    // Standard GHCNh PSV columns:
    // 0:STATION 1:Station_name 2:DATE 3:Year 4:Month 5:Day 6:Hour 7:Minute
    // 8:LATITUDE 9:LONGITUDE 10:ELEVATION 11:temperature
    // 12:temperature_Measurement_Code 13:temperature_Quality_Code
    std::vector<std::string> cols;
    cols.reserve(16);

    // Scan lines from bottom up to find the most recent valid, QC-passing temp
    size_t end = tailData.size();
    while (end > 0) {
        size_t nl = tailData.rfind('\n', end - 1);
        size_t lineStart = (nl == std::string::npos) ? 0 : (nl + 1);
        const std::string line = tailData.substr(lineStart, end - lineStart);
        end = (nl == std::string::npos) ? 0 : nl;

        if (line.size() < 20) continue;
        // Skip header or truncated first line from byte-range offset
        if (line.rfind(stationId, 0) != 0) continue;

        splitPipeLine(line, cols, 15);
        if (cols.size() < 12) continue;

        if (cols.size() > 13 && !isGoodTempQualityCode(cols[13])) continue;

        double tempC = 0.0;
        if (!parseDoubleStrict(cols[11], tempC)) continue;
        if (tempC < -100.0 || tempC > 60.0) continue;

        const int yr = std::atoi(cols[3].c_str());
        const int mo = std::atoi(cols[4].c_str());
        const int dy = std::atoi(cols[5].c_str());
        const int hr = std::atoi(cols[6].c_str());
        const int mn = std::atoi(cols[7].c_str());
        if (yr < 1900 || mo < 1 || mo > 12 || dy < 1 || dy > 31 || hr < 0 ||
            hr > 23 || mn < 0 || mn > 59) {
            continue;
        }

        const int64_t tsSec =
            daysFromCivil(yr, static_cast<unsigned>(mo),
                          static_cast<unsigned>(dy)) *
                86400 +
            static_cast<int64_t>(hr) * 3600 + static_cast<int64_t>(mn) * 60;
        if (tsSec < minAllowedTimestampSec) continue;

        double lat = fallbackLat;
        double lon = fallbackLon;
        double elev = fallbackElev;
        parseDoubleStrict(cols[8], lat);
        parseDoubleStrict(cols[9], lon);
        double parsedElev = 0.0;
        if (parseDoubleStrict(cols[10], parsedElev) && parsedElev > -500.0) {
            elev = parsedElev;
        }

        outPoint.stationId = "GHCNH_" + stationId;
        outPoint.latDeg = lat;
        outPoint.lonDeg = lon;
        outPoint.elevationM = elev;
        outPoint.value = tempC;
        outPoint.timestampSec = tsSec;
        return true;
    }

    return false;
}

void parseFullPsvHistory(const std::string &psvData,
                         const std::string &outputStationId,
                         double fallbackLat, double fallbackLon,
                         double fallbackElev, int64_t startUtc, int64_t endUtc,
                         std::vector<DataPoint> &outHistory) {
    int idxYear = 3;
    int idxMonth = 4;
    int idxDay = 5;
    int idxHour = 6;
    int idxMinute = 7;
    int idxLat = 8;
    int idxLon = 9;
    int idxElev = 10;
    int idxTemp = 11;
    int idxTempQc = 13;
    bool headerParsed = false;

    std::vector<std::string> cols;
    cols.reserve(20);

    size_t pos = 0;
    const size_t n = psvData.size();
    while (pos < n) {
        size_t eol = psvData.find('\n', pos);
        if (eol == std::string::npos) eol = n;
        const std::string line = psvData.substr(pos, eol - pos);
        pos = (eol < n) ? (eol + 1) : n;
        if (line.empty()) continue;

        if (!headerParsed) {
            splitPipeLine(line, cols, 32);
            for (size_t i = 0; i < cols.size(); ++i) {
                const std::string k = toLowerCopy(trimCopy(cols[i]));
                if (k == "year") idxYear = static_cast<int>(i);
                else if (k == "month") idxMonth = static_cast<int>(i);
                else if (k == "day") idxDay = static_cast<int>(i);
                else if (k == "hour") idxHour = static_cast<int>(i);
                else if (k == "minute") idxMinute = static_cast<int>(i);
                else if (k == "latitude") idxLat = static_cast<int>(i);
                else if (k == "longitude") idxLon = static_cast<int>(i);
                else if (k == "elevation") idxElev = static_cast<int>(i);
                else if (k == "temperature") idxTemp = static_cast<int>(i);
                else if (k == "temperature_quality_code")
                    idxTempQc = static_cast<int>(i);
            }
            headerParsed = true;
            continue;
        }

        const size_t needCols =
            static_cast<size_t>(std::max({idxYear, idxMonth, idxDay, idxHour,
                                          idxMinute, idxLat, idxLon, idxElev,
                                          idxTemp, idxTempQc})) +
            1;
        splitPipeLine(line, cols, needCols);
        if (cols.size() <= static_cast<size_t>(idxTemp)) continue;

        if (idxTempQc >= 0 &&
            cols.size() > static_cast<size_t>(idxTempQc) &&
            !isGoodTempQualityCode(cols[idxTempQc])) {
            continue;
        }

        double tempC = 0.0;
        if (!parseDoubleStrict(cols[idxTemp], tempC)) continue;
        if (tempC < -100.0 || tempC > 60.0) continue;

        const int yr = std::atoi(cols[idxYear].c_str());
        const int mo = std::atoi(cols[idxMonth].c_str());
        const int dy = std::atoi(cols[idxDay].c_str());
        const int hr = std::atoi(cols[idxHour].c_str());
        const int mn = std::atoi(cols[idxMinute].c_str());
        if (yr < 1900 || mo < 1 || mo > 12 || dy < 1 || dy > 31 || hr < 0 ||
            hr > 23 || mn < 0 || mn > 59) {
            continue;
        }

        const int64_t tsSec =
            daysFromCivil(yr, static_cast<unsigned>(mo),
                          static_cast<unsigned>(dy)) *
                86400 +
            static_cast<int64_t>(hr) * 3600 + static_cast<int64_t>(mn) * 60;
        if (tsSec < startUtc || tsSec > endUtc) continue;

        double lat = fallbackLat;
        double lon = fallbackLon;
        double elev = fallbackElev;
        parseDoubleStrict(cols[idxLat], lat);
        parseDoubleStrict(cols[idxLon], lon);
        double parsedElev = 0.0;
        if (parseDoubleStrict(cols[idxElev], parsedElev) &&
            parsedElev > -500.0) {
            elev = parsedElev;
        }

        DataPoint dp;
        dp.stationId = outputStationId;
        dp.latDeg = lat;
        dp.lonDeg = lon;
        dp.elevationM = elev;
        dp.value = tempC;
        dp.timestampSec = tsSec;
        outHistory.push_back(std::move(dp));
    }
}

} // namespace

NoaaGhcnhDataset::NoaaGhcnhDataset() {
    cfg_.id = "noaa_ghcnh";
    cfg_.name = "NOAA GHCNh Hourly Stations";
    cfg_.unit = "°C";
    cfg_.minVal = -30.0;
    cfg_.maxVal = 45.0;
    cfg_.uncertaintyFadeScale = 5.0;
    cfg_.useElevationPrior = true;
    cfg_.priorLapsePerKm = -6.5;
    cfg_.priorLapseStdPerKm = 4.0;
    cfg_.useLatitudeBaseline = true;
}

bool NoaaGhcnhDataset::ensureCatalogLoaded(const std::string &cacheDir) {
    {
        std::lock_guard<std::mutex> lock(catalogMutex_);
        if (!catalog_.empty()) return true;
    }

    const fs::path baseDir =
        cacheDir.empty() ? fs::path(".cache/data") : fs::path(cacheDir);
    const fs::path listPath = baseDir / "ghcnh" / "ghcnh-station-list.txt";

    std::string body;
    bool exists = false;
    const bool fresh = isFileFresh(listPath, kCatalogTtlSeconds, exists);
    bool haveData = false;
    if (fresh) {
        haveData = readFileString(listPath, body);
    }
    if (!haveData) {
        long httpCode = 0;
        if (httpGetRaw(kStationListUrl, body, httpCode, nullptr, 30L)) {
            writeFileStringAtomic(listPath, body);
            haveData = true;
        } else if (exists) {
            haveData = readFileString(listPath, body);
        }
    }
    if (!haveData || body.empty()) return false;

    std::vector<CatalogStation> parsed;
    parsed.reserve(40000);
    std::unordered_map<std::string, size_t> byId;
    byId.reserve(40000);

    size_t pos = 0;
    const size_t n = body.size();
    while (pos < n) {
        size_t eol = body.find('\n', pos);
        if (eol == std::string::npos) eol = n;
        const std::string line = body.substr(pos, eol - pos);
        pos = (eol < n) ? (eol + 1) : n;

        if (line.size() < 37) continue;

        // Fixed-width columns:
        // [0..11) ID, [12..20) LAT, [21..30) LON, [31..37) ELEV
        const std::string id = trimCopy(line.substr(0, 11));
        if (id.empty()) continue;

        double lat = 0.0, lon = 0.0;
        if (!parseDoubleStrict(line.substr(11, 10), lat)) continue;
        if (!parseDoubleStrict(line.substr(21, 10), lon)) continue;
        if (lat < -90.0 || lat > 90.0 || lon < -180.0 || lon > 180.0) continue;

        double elev = 0.0;
        double parsedElev = 0.0;
        if (parseDoubleStrict(line.substr(31, 7), parsedElev) &&
            parsedElev > -500.0) {
            elev = parsedElev;
        }

        CatalogStation st;
        st.id = id;
        st.latDeg = lat;
        st.lonDeg = lon;
        st.elevationM = elev;
        st.priority = stationActivityPriority(id);

        byId[st.id] = parsed.size();
        parsed.push_back(std::move(st));
    }

    if (parsed.empty()) return false;

    {
        std::lock_guard<std::mutex> lock(catalogMutex_);
        catalog_ = std::move(parsed);
        catalogById_ = std::move(byId);
    }
    return true;
}

bool NoaaGhcnhDataset::fetchOrUpdate(const std::string &cacheDir) {
    // Fast startup: only index the global ~38k station catalog; live PSV tails
    // are fetched on-demand per viewport via fetchViewportGrid().
    return ensureCatalogLoaded(cacheDir);
}

size_t NoaaGhcnhDataset::catalogSize() const {
    std::lock_guard<std::mutex> lock(catalogMutex_);
    return catalog_.size();
}

size_t NoaaGhcnhDataset::countCatalogInBounds(double minLat, double maxLat,
                                              double minLon,
                                              double maxLon) const {
    std::lock_guard<std::mutex> lock(catalogMutex_);
    size_t cnt = 0;
    for (const auto &st : catalog_) {
        if (st.latDeg >= minLat && st.latDeg <= maxLat &&
            st.lonDeg >= minLon && st.lonDeg <= maxLon) {
            ++cnt;
        }
    }
    return cnt;
}

bool NoaaGhcnhDataset::fetchViewportGrid(double minLat, double maxLat,
                                         double minLon, double maxLon,
                                         const std::string &cacheDir,
                                         std::vector<DataPoint> &outPoints) {
    outPoints.clear();
    if (!ensureCatalogLoaded(cacheDir)) return false;

    minLat = std::clamp(minLat, -90.0, 90.0);
    maxLat = std::clamp(maxLat, -90.0, 90.0);
    if (minLat > maxLat) std::swap(minLat, maxLat);
    if (minLon > maxLon) std::swap(minLon, maxLon);

    // Collect candidate stations inside viewport, skipping known 404s
    std::vector<CatalogStation> candidates;
    {
        std::lock_guard<std::mutex> lock(catalogMutex_);
        for (const auto &st : catalog_) {
            if (st.latDeg >= minLat && st.latDeg <= maxLat &&
                st.lonDeg >= minLon && st.lonDeg <= maxLon) {
                if (missingCurrentYear_.find(st.id) ==
                    missingCurrentYear_.end()) {
                    candidates.push_back(st);
                }
            }
        }
    }

    if (candidates.empty()) return false;

    // Sort candidates by activity priority descending
    std::stable_sort(candidates.begin(), candidates.end(),
                     [](const CatalogStation &a, const CatalogStation &b) {
                         return a.priority > b.priority;
                     });

    // Spatially stratify into an 8x6 grid to pick up to 48 well-distributed
    // stations across the viewport
    std::vector<CatalogStation> selected;
    selected.reserve(kMaxViewportStations);
    if (candidates.size() <= kMaxViewportStations) {
        selected = std::move(candidates);
    } else {
        constexpr int kCols = 8;
        constexpr int kRows = 6;
        const double latSpan = std::max(1e-4, maxLat - minLat);
        const double lonSpan = std::max(1e-4, maxLon - minLon);

        std::vector<bool> used(candidates.size(), false);
        std::vector<bool> cellFilled(static_cast<size_t>(kCols * kRows), false);

        // Pass 1: highest-priority station per spatial cell
        for (size_t i = 0;
             i < candidates.size() && selected.size() < kMaxViewportStations;
             ++i) {
            const int cx = std::clamp(
                static_cast<int>(((candidates[i].lonDeg - minLon) / lonSpan) *
                                 kCols),
                0, kCols - 1);
            const int cy = std::clamp(
                static_cast<int>(((candidates[i].latDeg - minLat) / latSpan) *
                                 kRows),
                0, kRows - 1);
            const size_t cellIdx = static_cast<size_t>(cy * kCols + cx);
            if (!cellFilled[cellIdx]) {
                cellFilled[cellIdx] = true;
                used[i] = true;
                selected.push_back(candidates[i]);
            }
        }

        // Pass 2: fill remaining slots up to 48 by priority
        for (size_t i = 0;
             i < candidates.size() && selected.size() < kMaxViewportStations;
             ++i) {
            if (!used[i]) {
                selected.push_back(candidates[i]);
            }
        }
    }

    const int year = currentUtcYear();
    const std::string yearStr = std::to_string(year);
    const int64_t nowSec = std::chrono::duration_cast<std::chrono::seconds>(
                               std::chrono::system_clock::now()
                                   .time_since_epoch())
                               .count();
    const int64_t minAllowedTs = nowSec - 14 * 86400; // ignore stale >14d rows
    const fs::path baseDir =
        cacheDir.empty() ? fs::path(".cache/data") : fs::path(cacheDir);
    const fs::path psvDir = baseDir / "ghcnh" / "psv";

    std::atomic<size_t> nextIdx{0};
    std::mutex resultMutex;
    std::vector<std::string> newlyMissing;

    const size_t numThreads = std::min(kNumWorkerThreads, selected.size());
    std::vector<std::thread> workers;
    workers.reserve(numThreads);

    for (size_t t = 0; t < numThreads; ++t) {
        workers.emplace_back([&]() {
            while (true) {
                const size_t i = nextIdx.fetch_add(1, std::memory_order_relaxed);
                if (i >= selected.size()) break;

                const CatalogStation &st = selected[i];
                const fs::path tailCachePath =
                    psvDir / ("tail_" + st.id + "_" + yearStr + ".psv");

                std::string tailBody;
                bool exists = false;
                const bool fresh =
                    isFileFresh(tailCachePath, kLivePsvTtlSeconds, exists);
                bool ok = false;
                if (fresh) {
                    ok = readFileString(tailCachePath, tailBody);
                }
                if (!ok) {
                    const std::string url = std::string(kPsvByYearBaseUrl) +
                                            yearStr + "/psv/GHCNh_" + st.id +
                                            "_" + yearStr + ".psv";
                    long httpCode = 0;
                    if (httpGetRaw(url, tailBody, httpCode, "-16384", 12L)) {
                        writeFileStringAtomic(tailCachePath, tailBody);
                        ok = true;
                    } else if (httpCode == 404) {
                        std::lock_guard<std::mutex> lk(resultMutex);
                        newlyMissing.push_back(st.id);
                    } else if (exists) {
                        ok = readFileString(tailCachePath, tailBody);
                    }
                }

                if (ok) {
                    DataPoint dp;
                    if (parseTailLatestTemp(tailBody, st.id, st.latDeg,
                                            st.lonDeg, st.elevationM,
                                            minAllowedTs, dp)) {
                        std::lock_guard<std::mutex> lk(resultMutex);
                        outPoints.push_back(std::move(dp));
                    }
                }
            }
        });
    }

    for (auto &w : workers) {
        if (w.joinable()) w.join();
    }

    if (!newlyMissing.empty()) {
        std::lock_guard<std::mutex> lock(catalogMutex_);
        for (const auto &id : newlyMissing) {
            missingCurrentYear_.insert(id);
        }
    }

    return !outPoints.empty();
}

bool NoaaGhcnhDataset::fetchStationHistory(
    const std::vector<std::string> &stationIds, int64_t startUtc,
    int64_t endUtc, const std::string &cacheDir,
    std::vector<DataPoint> &outHistory,
    std::function<void(float)> progressCb) {
    outHistory.clear();
    if (stationIds.empty() || endUtc < startUtc) return false;

    ensureCatalogLoaded(cacheDir);

    const int startYear = unixToUtcYear(startUtc);
    const int endYear = unixToUtcYear(endUtc);
    const int curYear = currentUtcYear();

    const fs::path baseDir =
        cacheDir.empty() ? fs::path(".cache/data") : fs::path(cacheDir);
    const fs::path psvDir = baseDir / "ghcnh" / "psv";

    for (size_t i = 0; i < stationIds.size(); ++i) {
        const std::string &sid = stationIds[i];
        std::string rawId = sid;
        if (rawId.rfind("GHCNH_", 0) == 0) {
            rawId = rawId.substr(6);
        }

        double fallbackLat = 0.0, fallbackLon = 0.0, fallbackElev = 0.0;
        {
            std::lock_guard<std::mutex> lock(catalogMutex_);
            if (const auto it = catalogById_.find(rawId);
                it != catalogById_.end()) {
                fallbackLat = catalog_[it->second].latDeg;
                fallbackLon = catalog_[it->second].lonDeg;
                fallbackElev = catalog_[it->second].elevationM;
            }
        }

        for (int yr = startYear; yr <= endYear; ++yr) {
            const std::string yrStr = std::to_string(yr);
            const fs::path psvPath =
                psvDir / ("GHCNh_" + rawId + "_" + yrStr + ".psv");
            const int ttl =
                (yr < curYear) ? kPastPsvTtlSeconds : kLivePsvTtlSeconds;

            std::string body;
            bool exists = false;
            const bool fresh = isFileFresh(psvPath, ttl, exists);
            bool ok = false;
            if (fresh) {
                ok = readFileString(psvPath, body);
            }
            if (!ok) {
                const std::string url = std::string(kPsvByYearBaseUrl) + yrStr +
                                        "/psv/GHCNh_" + rawId + "_" + yrStr +
                                        ".psv";
                long httpCode = 0;
                if (httpGetRaw(url, body, httpCode, nullptr, 35L)) {
                    writeFileStringAtomic(psvPath, body);
                    ok = true;
                } else if (exists) {
                    ok = readFileString(psvPath, body);
                }
            }

            if (ok) {
                parseFullPsvHistory(body, sid, fallbackLat, fallbackLon,
                                    fallbackElev, startUtc, endUtc, outHistory);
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
