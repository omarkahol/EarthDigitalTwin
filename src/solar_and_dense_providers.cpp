#include "solar_and_dense_providers.hpp"

#include "http_utils.hpp"
#include "mini_json.hpp"

#include <zlib.h>

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <mutex>
#include <sstream>
#include <string>
#include <string_view>
#include <thread>
#include <unordered_map>
#include <vector>

namespace fs = std::filesystem;

namespace {

// ============================================================================
// Common Utilities
// ============================================================================

constexpr int kObsCacheTtlSec = 900;     // 15 minutes
constexpr int kMetaCacheTtlSec = 86400;  // 24 hours

std::string trim(std::string_view sv) {
    size_t b = 0;
    while (b < sv.size() &&
           std::isspace(static_cast<unsigned char>(sv[b]))) {
        ++b;
    }
    size_t e = sv.size();
    while (e > b &&
           std::isspace(static_cast<unsigned char>(sv[e - 1]))) {
        --e;
    }
    return std::string(sv.substr(b, e - b));
}

std::string toLowerAscii(std::string_view sv) {
    std::string out;
    out.reserve(sv.size());
    for (char c : sv) {
        out.push_back(static_cast<char>(
            std::tolower(static_cast<unsigned char>(c))));
    }
    return out;
}

bool parseDoubleStrict(std::string_view sv, double &out) {
    const std::string s = trim(sv);
    if (s.empty() || s == "NaN" || s == "nan" || s == "null" ||
        s == "---" || s == "-") {
        return false;
    }
    char *end = nullptr;
    const double v = std::strtod(s.c_str(), &end);
    if (end == s.c_str() || !std::isfinite(v)) return false;
    out = v;
    return true;
}

std::vector<std::string_view> splitView(std::string_view line, char delim) {
    std::vector<std::string_view> out;
    size_t pos = 0;
    while (pos <= line.size()) {
        size_t next = line.find(delim, pos);
        if (next == std::string_view::npos) {
            out.push_back(line.substr(pos));
            break;
        }
        out.push_back(line.substr(pos, next - pos));
        pos = next + 1;
    }
    return out;
}

int64_t timegmPortable(std::tm &tmUtc) {
#if defined(_WIN32)
    return static_cast<int64_t>(_mkgmtime(&tmUtc));
#else
    return static_cast<int64_t>(timegm(&tmUtc));
#endif
}

// Parses ISO-8601 UTC timestamp "YYYY-MM-DDTHH:MM:SS..." or "YYYY-MM-DD HH:MM:SS".
int64_t parseIsoUtc(const std::string &s, int64_t fallback) {
    if (s.size() < 16) return fallback;
    int yr = 0, mo = 0, dy = 0, hr = 0, mn = 0, sc = 0;
    if (std::sscanf(s.c_str(), "%d-%d-%d%*c%d:%d:%d", &yr, &mo, &dy, &hr, &mn,
                    &sc) < 5) {
        return fallback;
    }
    std::tm t{};
    t.tm_year = yr - 1900;
    t.tm_mon = mo - 1;
    t.tm_mday = dy;
    t.tm_hour = hr;
    t.tm_min = mn;
    t.tm_sec = sc;
    const int64_t ts = timegmPortable(t);
    return (ts > 0) ? ts : fallback;
}

// Parses DWD YYYYMMDDHHMM UTC timestamp.
int64_t parseDwdTimestamp(std::string_view sv, int64_t fallback) {
    const std::string s = trim(sv);
    if (s.size() < 12) return fallback;
    int yr = 0, mo = 0, dy = 0, hr = 0, mn = 0;
    if (std::sscanf(s.c_str(), "%4d%2d%2d%2d%2d", &yr, &mo, &dy, &hr, &mn) !=
        5) {
        return fallback;
    }
    std::tm t{};
    t.tm_year = yr - 1900;
    t.tm_mon = mo - 1;
    t.tm_mday = dy;
    t.tm_hour = hr;
    t.tm_min = mn;
    t.tm_sec = 0;
    const int64_t ts = timegmPortable(t);
    return (ts > 0) ? ts : fallback;
}

std::string formatUtcDate(int64_t utcSec, const char *fmt) {
    std::time_t tt = static_cast<std::time_t>(utcSec);
    std::tm tmUtc{};
#if defined(_WIN32)
    gmtime_s(&tmUtc, &tt);
#else
    gmtime_r(&tt, &tmUtc);
#endif
    char buf[64];
    std::strftime(buf, sizeof(buf), fmt, &tmUtc);
    return std::string(buf);
}

// Extracts the first data file (preferably .txt / .csv) from an in-memory ZIP
// archive using zlib raw DEFLATE (method 8) or stored (method 0).
bool extractFirstTextFromZip(const std::string &zipData, std::string &outText) {
    outText.clear();
    const size_t n = zipData.size();
    const auto *b = reinterpret_cast<const uint8_t *>(zipData.data());

    auto readU16 = [&](size_t off) -> uint16_t {
        return static_cast<uint16_t>(b[off]) |
               (static_cast<uint16_t>(b[off + 1]) << 8);
    };
    auto readU32 = [&](size_t off) -> uint32_t {
        return static_cast<uint32_t>(b[off]) |
               (static_cast<uint32_t>(b[off + 1]) << 8) |
               (static_cast<uint32_t>(b[off + 2]) << 16) |
               (static_cast<uint32_t>(b[off + 3]) << 24);
    };

    // Locate End of Central Directory (EOCD) signature 0x06054b50 from tail.
    size_t eocd = std::string::npos;
    const size_t minSearch = (n > 65557) ? (n - 65557) : 0;
    for (size_t i = (n >= 22 ? n - 22 : 0); i >= minSearch; --i) {
        if (i + 22 <= n && b[i] == 0x50 && b[i + 1] == 0x4b &&
            b[i + 2] == 0x05 && b[i + 3] == 0x06) {
            eocd = i;
            break;
        }
        if (i == 0) break;
    }

    struct EntryInfo {
        uint16_t method{0};
        uint32_t compSize{0};
        uint32_t uncompSize{0};
        uint32_t localOffset{0};
        std::string name;
    };
    std::vector<EntryInfo> entries;

    if (eocd != std::string::npos) {
        const uint16_t totalEntries = readU16(eocd + 10);
        const uint32_t cdOffset = readU32(eocd + 16);
        size_t off = cdOffset;
        for (uint16_t i = 0; i < totalEntries && off + 46 <= n; ++i) {
            if (b[off] != 0x50 || b[off + 1] != 0x4b || b[off + 2] != 0x01 ||
                b[off + 3] != 0x02) {
                break;
            }
            EntryInfo info;
            info.method = readU16(off + 10);
            info.compSize = readU32(off + 20);
            info.uncompSize = readU32(off + 24);
            const uint16_t nameLen = readU16(off + 28);
            const uint16_t extraLen = readU16(off + 30);
            const uint16_t commentLen = readU16(off + 32);
            info.localOffset = readU32(off + 42);
            if (off + 46 + nameLen <= n) {
                info.name.assign(reinterpret_cast<const char *>(b + off + 46),
                                 nameLen);
            }
            entries.push_back(std::move(info));
            off += 46 + nameLen + extraLen + commentLen;
        }
    } else if (n >= 30 && b[0] == 0x50 && b[1] == 0x4b && b[2] == 0x03 &&
               b[3] == 0x04) {
        // Fallback: single local file header at offset 0.
        EntryInfo info;
        info.method = readU16(8);
        info.compSize = readU32(18);
        info.uncompSize = readU32(22);
        info.localOffset = 0;
        entries.push_back(std::move(info));
    }

    if (entries.empty()) return false;

    // Prefer produkt_*.txt (DWD data file) over Metadaten_*.txt.
    size_t bestIdx = 0;
    for (size_t i = 0; i < entries.size(); ++i) {
        const std::string low = toLowerAscii(entries[i].name);
        if (low.find("produkt") != std::string::npos &&
            low.find(".txt") != std::string::npos) {
            bestIdx = i;
            break;
        }
        if (low.find(".txt") != std::string::npos ||
            low.find(".csv") != std::string::npos) {
            bestIdx = i;
        }
    }

    const EntryInfo &e = entries[bestIdx];
    const size_t lh = e.localOffset;
    if (lh + 30 > n || b[lh] != 0x50 || b[lh + 1] != 0x4b ||
        b[lh + 2] != 0x03 || b[lh + 3] != 0x04) {
        return false;
    }
    const uint16_t lhNameLen = readU16(lh + 26);
    const uint16_t lhExtraLen = readU16(lh + 28);
    const size_t dataOff = lh + 30 + lhNameLen + lhExtraLen;
    if (dataOff >= n) return false;
    const size_t availComp =
        (e.compSize > 0 && dataOff + e.compSize <= n) ? e.compSize
                                                      : (n - dataOff);

    if (e.method == 0) {
        outText.assign(reinterpret_cast<const char *>(b + dataOff), availComp);
        return !outText.empty();
    }
    if (e.method != 8) return false;

    z_stream zs{};
    zs.next_in = const_cast<Bytef *>(reinterpret_cast<const Bytef *>(b + dataOff));
    zs.avail_in = static_cast<uInt>(availComp);
    if (inflateInit2(&zs, -MAX_WBITS) != Z_OK) {
        return false;
    }

    if (e.uncompSize > 0 && e.uncompSize < 32u * 1024u * 1024u) {
        outText.reserve(e.uncompSize);
    }
    char chunk[16384];
    int ret = Z_OK;
    while (ret == Z_OK) {
        zs.next_out = reinterpret_cast<Bytef *>(chunk);
        zs.avail_out = static_cast<uInt>(sizeof(chunk));
        ret = inflate(&zs, Z_NO_FLUSH);
        const size_t have = sizeof(chunk) - zs.avail_out;
        if (have > 0) {
            outText.append(chunk, have);
            if (outText.size() > 64u * 1024u * 1024u) break;
        }
        if (ret == Z_STREAM_END) break;
    }
    inflateEnd(&zs);
    return !outText.empty() && (ret == Z_STREAM_END || ret == Z_OK);
}

// ============================================================================
// 1. NLR MIDC (Reference Pyranometer 1-min Calibrated Solar Network)
// ============================================================================
class NlrMidcSolarProvider final : public IStationProvider {
  public:
    std::string name() const override { return "NLR-MIDC"; }
    GeoBounds bounds() const override { return {18.0, 50.0, -160.0, -65.0}; }
    bool isGlobal() const override { return false; }
    ProviderTier providerTier() const override {
        return ProviderTier::StartupBackbone;
    }
    QualityTier qualityTier() const override {
        return QualityTier::ReferencePyranometer;
    }
    VarMask supportedVars() const override {
        return VarMask::SolarGhi | VarMask::Temp | VarMask::Wind |
               VarMask::Humidity | VarMask::Pressure;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();

        struct MidcSite {
            const char *code;
            double lat;
            double lon;
            double elevM;
            int tzOffsetHours; // Standard time offset from UTC (e.g. MST = -7)
        };
        static const MidcSite kSites[] = {
            {"BMS", 39.7423, -105.1785, 1828.0, -7},
            {"NWTC", 39.9106, -105.2347, 1855.0, -7},
            {"FCM4", 39.90625, -105.22523, 1847.0, -7},
            {"MCMT", 39.73916, -105.17018, 1758.0, -7},
            {"ESIF", 39.7427, -105.1701, 1793.0, -7},
            {"STAC", 39.75685, -104.62025, 1674.0, -7},
            {"UOSMRL", 44.0467, -123.0743, 133.0, -8},
            {"OSUBUR", 43.5192, -119.02162, 1270.0, -8},
            {"OSUHER", 45.81844, -119.28472, 188.0, -8},
            {"UWSEA", 47.65387, -122.30948, 70.0, -8},
            {"ULL", 30.20506, -92.39793, 5.0, -6},
            {"UFL", 29.62697, -82.36085, 27.0, -5},
            {"UAT", 32.22969, -110.95534, 786.0, -7},
            {"UNLV", 36.11412, -115.14446, 615.0, -8},
            {"UTPASRL", 26.3059, -98.1716, 45.0, -6},
        };
        constexpr size_t kNumSites = sizeof(kSites) / sizeof(kSites[0]);

        const int64_t nowUtc = static_cast<int64_t>(std::time(nullptr));
        const std::string todayStr = formatUtcDate(nowUtc, "%Y%m%d");
        const std::string yestStr = formatUtcDate(nowUtc - 86400, "%Y%m%d");

        std::atomic<size_t> nextIdx{0};
        std::mutex outMtx;
        const size_t numThreads = std::min<size_t>(6, kNumSites);

        auto worker = [&]() {
            while (true) {
                const size_t idx = nextIdx.fetch_add(1);
                if (idx >= kNumSites) break;
                const auto &s = kSites[idx];

                // Try today first (fast & small); fall back to yesterday if
                // site hasn't rolled over its local midnight yet.
                std::string body;
                bool ok = false;
                for (int attempt = 0; attempt < 2 && !ok; ++attempt) {
                    const std::string &d = (attempt == 0) ? todayStr : yestStr;
                    const std::string url =
                        std::string("https://midcdmz.nlr.gov/apps/data_api.pl?site=") +
                        s.code + "&begin=" + d + "&end=" + d;
                    const std::string cpath =
                        (fs::path(cacheDir) / "providers" /
                         (std::string("nlr_midc_") + s.code + "_" + d + ".csv"))
                            .string();
                    if (http_utils::httpGetCached(url, cpath, kObsCacheTtlSec,
                                                  body, 15L)) {
                        if (body.find(',') != std::string::npos &&
                            body.find("<html") == std::string::npos &&
                            body.find("Error:") == std::string::npos &&
                            body.find('\n') != std::string::npos) {
                            ok = true;
                        }
                    }
                }
                if (!ok) continue;

                // Split header and find the last non-empty data row.
                const size_t firstNl = body.find('\n');
                if (firstNl == std::string::npos) continue;
                std::string_view headerLine(body.data(), firstNl);
                if (!headerLine.empty() && headerLine.back() == '\r') {
                    headerLine.remove_suffix(1);
                }

                // Walk backward from end to find last valid data line.
                size_t endPos = body.size();
                std::string_view lastLine;
                while (endPos > firstNl + 1) {
                    size_t nl = body.rfind('\n', endPos - 1);
                    size_t start = (nl == std::string::npos) ? 0 : nl + 1;
                    std::string_view cand(body.data() + start, endPos - start);
                    while (!cand.empty() &&
                           (cand.back() == '\r' || cand.back() == '\n' ||
                            cand.back() == ' ')) {
                        cand.remove_suffix(1);
                    }
                    if (!cand.empty() && cand.find(',') != std::string_view::npos &&
                        start > firstNl) {
                        lastLine = cand;
                        break;
                    }
                    if (nl == std::string::npos || nl <= firstNl) break;
                    endPos = nl;
                }
                if (lastLine.empty()) continue;

                auto headers = splitView(headerLine, ',');
                auto vals = splitView(lastLine, ',');
                if (headers.size() < 4 || vals.size() < 4) continue;

                // Locate best columns by header text.
                int ghiCol = -1, ghiPrio = 99;
                int tempCol = -1, tempPrio = 99;
                int windCol = -1, windPrio = 99;
                int wdirCol = -1;
                int rhCol = -1;
                int presCol = -1;

                for (size_t c = 0; c < headers.size() && c < vals.size(); ++c) {
                    const std::string h = toLowerAscii(headers[c]);
                    if (h.find("[w/m^2]") != std::string::npos &&
                        h.find("global") != std::string::npos &&
                        h.find("40-") == std::string::npos &&
                        h.find("90-") == std::string::npos &&
                        h.find("normal") == std::string::npos &&
                        h.find("1-axis") == std::string::npos &&
                        h.find("poa") == std::string::npos &&
                        h.find("uv") == std::string::npos &&
                        h.find("stdev") == std::string::npos &&
                        h.find("stddev") == std::string::npos) {
                        int prio = 10;
                        if (h.find("cmp22") != std::string::npos) prio = 1;
                        else if (h.find("horizontal") != std::string::npos ||
                                 h.find("horiz") != std::string::npos) prio = 2;
                        else if (h.find("spp") != std::string::npos ||
                                 h.find("psp") != std::string::npos) prio = 3;
                        else if (h.find("global [w/m^2]") != std::string::npos) prio = 4;
                        if (prio < ghiPrio) {
                            ghiPrio = prio;
                            ghiCol = static_cast<int>(c);
                        }
                    } else if (h.find("[deg c]") != std::string::npos &&
                               h.find("logger") == std::string::npos &&
                               h.find("cr1000") == std::string::npos &&
                               h.find("cr3000") == std::string::npos &&
                               h.find("cr800") == std::string::npos &&
                               h.find("chp1") == std::string::npos &&
                               h.find("lab") == std::string::npos &&
                               h.find("501a") == std::string::npos &&
                               h.find("cuv") == std::string::npos &&
                               h.find("uv") == std::string::npos &&
                               h.find("stdev") == std::string::npos) {
                        int prio = 10;
                        if (h.find("air temperature") != std::string::npos) prio = 1;
                        else if (h.find("tower dry bulb") != std::string::npos) prio = 2;
                        else if (h.find("dry bulb") != std::string::npos) prio = 3;
                        if (prio < tempPrio) {
                            tempPrio = prio;
                            tempCol = static_cast<int>(c);
                        }
                    } else if (h.find("[m/s]") != std::string::npos &&
                               h.find("wind speed") != std::string::npos &&
                               h.find("peak") == std::string::npos &&
                               h.find("stdev") == std::string::npos) {
                        int prio = 10;
                        if (h.find("10m") != std::string::npos ||
                            h.find("19ft") != std::string::npos ||
                            h.find("33ft") != std::string::npos) prio = 1;
                        else if (h.find("avg") != std::string::npos) prio = 2;
                        if (prio < windPrio) {
                            windPrio = prio;
                            windCol = static_cast<int>(c);
                        }
                    } else if (wdirCol < 0 &&
                               h.find("wind direction") != std::string::npos &&
                               h.find("std") == std::string::npos) {
                        wdirCol = static_cast<int>(c);
                    } else if (rhCol < 0 && h.find("[%]") != std::string::npos &&
                               (h.find("humidity") != std::string::npos ||
                                h.find("tower rh") != std::string::npos ||
                                h.find("deck rh") != std::string::npos) &&
                               h.find("lab") == std::string::npos) {
                        rhCol = static_cast<int>(c);
                    } else if (presCol < 0 &&
                               h.find("pressure") != std::string::npos &&
                               (h.find("mbar") != std::string::npos ||
                                h.find("hpa") != std::string::npos)) {
                        presCol = static_cast<int>(c);
                    }
                }

                // Compute UTC timestamp from Year (col 1), DOY (col 2), HHMM (col 3).
                int64_t obsUtc = nowUtc;
                double yrD = 0.0, doyD = 0.0, hhmmD = 0.0;
                if (parseDoubleStrict(vals[1], yrD) &&
                    parseDoubleStrict(vals[2], doyD) &&
                    parseDoubleStrict(vals[3], hhmmD)) {
                    const int yr = static_cast<int>(yrD);
                    const int doy = static_cast<int>(doyD);
                    const int hhmm = static_cast<int>(hhmmD);
                    std::tm t{};
                    t.tm_year = yr - 1900;
                    t.tm_mon = 0;
                    t.tm_mday = 1;
                    t.tm_hour = hhmm / 100;
                    t.tm_min = hhmm % 100;
                    const int64_t baseUtc = timegmPortable(t);
                    if (baseUtc > 0) {
                        obsUtc = baseUtc + static_cast<int64_t>(doy - 1) * 86400 -
                                 static_cast<int64_t>(s.tzOffsetHours) * 3600;
                    }
                }

                StationObs obs;
                obs.stationId = std::string("MIDC_") + s.code;
                obs.latDeg = s.lat;
                obs.lonDeg = s.lon;
                obs.elevationM = s.elevM;
                obs.hasElevation = true;
                obs.timestampSec = obsUtc;
                obs.qualityTier = QualityTier::ReferencePyranometer;

                double v = 0.0;
                if (ghiCol >= 0 && parseDoubleStrict(vals[ghiCol], v) &&
                    v > -50.0 && v < 2000.0) {
                    double wm2 = 0.0;
                    int64_t midSec = obsUtc;
                    if (normalizeSolarWm2(std::max(0.0, v), SolarUnit::Wm2, 60,
                                          obsUtc, wm2, midSec)) {
                        obs.solarWm2 = wm2;
                        obs.solarTimestampSec = midSec;
                    }
                }
                if (tempCol >= 0 && parseDoubleStrict(vals[tempCol], v) &&
                    v >= -60.0 && v <= 60.0) {
                    obs.tempC = v;
                }
                if (windCol >= 0 && parseDoubleStrict(vals[windCol], v) &&
                    v >= 0.0 && v <= 80.0) {
                    obs.windSpeedMs = v;
                }
                if (wdirCol >= 0 && parseDoubleStrict(vals[wdirCol], v) &&
                    v >= 0.0 && v <= 360.0) {
                    obs.windDirDeg = v;
                }
                if (rhCol >= 0 && parseDoubleStrict(vals[rhCol], v) &&
                    v >= 0.0 && v <= 105.0) {
                    obs.humidityPct = std::clamp(v, 0.0, 100.0);
                }
                if (presCol >= 0 && parseDoubleStrict(vals[presCol], v) &&
                    v >= 500.0 && v <= 1100.0) {
                    obs.pressureHpa = v;
                    obs.pressureRef = 2; // PressureRef::Station
                }

                if (obs.solarWm2.has_value() || obs.tempC.has_value() ||
                    obs.windSpeedMs.has_value() ||
                    obs.humidityPct.has_value() || obs.pressureHpa.has_value()) {
                    std::lock_guard<std::mutex> lk(outMtx);
                    out.push_back(std::move(obs));
                }
            }
        };

        std::vector<std::thread> threads;
        threads.reserve(numThreads);
        for (size_t i = 0; i < numThreads; ++i) threads.emplace_back(worker);
        for (auto &t : threads) t.join();

        return !out.empty();
    }
};

// ============================================================================
// 2. NOAA GML ERDDAP Global Baseline Observatories (BSRN-Grade)
// ============================================================================
class NoaaGmlErddapProvider final : public IStationProvider {
  public:
    std::string name() const override { return "NOAA-GML-ERDDAP"; }
    GeoBounds bounds() const override { return {-90.0, 90.0, -180.0, 180.0}; }
    bool isGlobal() const override { return true; }
    ProviderTier providerTier() const override {
        return ProviderTier::StartupBackbone;
    }
    QualityTier qualityTier() const override {
        return QualityTier::ReferencePyranometer;
    }
    VarMask supportedVars() const override {
        return VarMask::SolarGhi | VarMask::Temp | VarMask::Wind |
               VarMask::Humidity | VarMask::Pressure;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();

        // 1. Fetch cached ERDDAP allDatasets index to discover exact maxTime
        //    for each baseline radiation & meteorology dataset.
        const std::string idxUrl =
            "https://erddap.gml.noaa.gov/erddap/tabledap/allDatasets.csv?"
            "datasetID,maxTime";
        const std::string idxCache =
            (fs::path(cacheDir) / "providers" / "noaa_gml_erddap_index.csv")
                .string();
        std::string idxCsv;
        if (!http_utils::httpGetCached(idxUrl, idxCache, 21600, idxCsv, 15L)) {
            return false;
        }

        const int64_t nowUtc = static_cast<int64_t>(std::time(nullptr));
        const int64_t minAcceptableUtc = nowUtc - 60LL * 86400LL; // within 60 days

        struct DsTask {
            std::string id;
            int64_t maxTimeUtc{0};
            bool isRadiation{false};
        };
        std::vector<DsTask> tasks;

        std::istringstream iss(idxCsv);
        std::string line;
        while (std::getline(iss, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            const size_t comma = line.find(',');
            if (comma == std::string::npos) continue;
            const std::string id = line.substr(0, comma);
            const std::string maxT = line.substr(comma + 1);
            const bool isRad =
                (id.rfind("radiation_baseline_", 0) == 0 &&
                 id.find("_minute") != std::string::npos);
            const bool isMet =
                (id.rfind("meteorology_met_insitu_minute_averages_", 0) == 0);
            if (!isRad && !isMet) continue;

            const int64_t ts = parseIsoUtc(maxT, 0);
            if (ts < minAcceptableUtc) continue;
            tasks.push_back(DsTask{id, ts, isRad});
        }
        if (tasks.empty()) return false;

        std::unordered_map<std::string, StationObs> bySite;
        std::mutex mapMtx;
        std::atomic<size_t> nextIdx{0};
        const size_t numThreads = std::min<size_t>(5, tasks.size());

        auto worker = [&]() {
            while (true) {
                const size_t i = nextIdx.fetch_add(1);
                if (i >= tasks.size()) break;
                const auto &task = tasks[i];
                const std::string startIso =
                    formatUtcDate(task.maxTimeUtc - 600, "%Y-%m-%dT%H:%M:%SZ");

                std::string url;
                if (task.isRadiation) {
                    url = "https://erddap.gml.noaa.gov/erddap/tabledap/" +
                          task.id +
                          ".csv?time,site_code,latitude,longitude,elevation,"
                          "dw_solar,temp&time%3E%3D" +
                          startIso;
                } else {
                    url = "https://erddap.gml.noaa.gov/erddap/tabledap/" +
                          task.id +
                          ".csv?time,site_code,latitude,longitude,elevation,"
                          "air_temperature_2m,wind_speed,wind_direction,"
                          "relative_humidity,pressure&time%3E%3D" +
                          startIso;
                }

                const std::string cpath =
                    (fs::path(cacheDir) / "providers" /
                     ("noaa_gml_" + task.id + ".csv"))
                        .string();
                std::string body;
                if (!http_utils::httpGetCached(url, cpath, kObsCacheTtlSec,
                                               body, 15L)) {
                    continue;
                }

                // Parse rows (skip first 2 header/unit rows) and take latest valid values.
                std::istringstream bss(body);
                std::string row;
                int lineNo = 0;
                std::string siteCode;
                double lat = 0.0, lon = 0.0, elev = 0.0;
                int64_t bestTs = 0;
                int64_t ghiMidSec = 0;
                std::optional<double> ghi, temp, wind, wdir, rh, pres;

                while (std::getline(bss, row)) {
                    if (!row.empty() && row.back() == '\r') row.pop_back();
                    if (++lineNo <= 2 || row.empty()) continue;
                    auto cols = splitView(row, ',');
                    if (cols.size() < 7) continue;

                    double la = 0.0, lo = 0.0, el = 0.0;
                    if (!parseDoubleStrict(cols[2], la) ||
                        !parseDoubleStrict(cols[3], lo)) {
                        continue;
                    }
                    parseDoubleStrict(cols[4], el);
                    siteCode = trim(cols[1]);
                    lat = la;
                    lon = lo;
                    elev = el;
                    bestTs = parseIsoUtc(std::string(cols[0]), task.maxTimeUtc);

                    double v = 0.0;
                    if (task.isRadiation) {
                        if (parseDoubleStrict(cols[5], v) && v > -20.0 &&
                            v < 1800.0) {
                            double wm2 = 0.0;
                            int64_t midSec = bestTs;
                            if (normalizeSolarWm2(std::max(0.0, v),
                                                  SolarUnit::Wm2, 60, bestTs,
                                                  wm2, midSec)) {
                                ghi = wm2;
                                ghiMidSec = midSec;
                            }
                        }
                        if (parseDoubleStrict(cols[6], v) && v >= -90.0 &&
                            v <= 60.0) {
                            temp = v;
                        }
                    } else if (cols.size() >= 10) {
                        if (parseDoubleStrict(cols[5], v) && v >= -90.0 &&
                            v <= 60.0) {
                            temp = v;
                        }
                        if (parseDoubleStrict(cols[6], v) && v >= 0.0 &&
                            v <= 80.0) {
                            wind = v;
                        }
                        if (parseDoubleStrict(cols[7], v) && v >= 0.0 &&
                            v <= 360.0) {
                            wdir = v;
                        }
                        if (parseDoubleStrict(cols[8], v) && v >= 0.0 &&
                            v <= 105.0) {
                            rh = std::clamp(v, 0.0, 100.0);
                        }
                        if (parseDoubleStrict(cols[9], v) && v >= 500.0 &&
                            v <= 1100.0) {
                            pres = v;
                        }
                    }
                }

                if (siteCode.empty()) continue;
                std::lock_guard<std::mutex> lk(mapMtx);
                auto &obs = bySite[siteCode];
                if (obs.stationId.empty()) {
                    obs.stationId = "GML_" + siteCode;
                    obs.latDeg = lat;
                    obs.lonDeg = lon;
                    obs.elevationM = elev;
                    obs.hasElevation = true;
                    obs.timestampSec = bestTs;
                    obs.qualityTier = QualityTier::ReferencePyranometer;
                }
                if (bestTs > obs.timestampSec) obs.timestampSec = bestTs;
                if (ghi.has_value()) {
                    obs.solarWm2 = ghi;
                    if (ghiMidSec > 0) obs.solarTimestampSec = ghiMidSec;
                }
                if (temp.has_value()) obs.tempC = temp;
                if (wind.has_value()) obs.windSpeedMs = wind;
                if (wdir.has_value()) obs.windDirDeg = wdir;
                if (rh.has_value()) obs.humidityPct = rh;
                if (pres.has_value()) {
                    obs.pressureHpa = pres;
                    obs.pressureRef = 2; // PressureRef::Station
                }
            }
        };

        std::vector<std::thread> threads;
        threads.reserve(numThreads);
        for (size_t i = 0; i < numThreads; ++i) threads.emplace_back(worker);
        for (auto &t : threads) t.join();

        out.reserve(bySite.size());
        for (auto &[k, v] : bySite) {
            if (v.solarWm2.has_value() || v.tempC.has_value() ||
                v.windSpeedMs.has_value() || v.humidityPct.has_value() ||
                v.pressureHpa.has_value()) {
                out.push_back(std::move(v));
            }
        }
        return !out.empty();
    }
};

// ============================================================================
// Shared DWD Station Metadata & Directory Index Helper
// ============================================================================
struct DwdStationMeta {
    std::string id5; // 5-digit zero-padded ID
    double lat{0.0};
    double lon{0.0};
    double elevM{0.0};
};

bool fetchDwdMetaAndZips(
    const std::string &baseUrl, const std::string &metaFile,
    const std::string &zipPrefix, const std::string &cachePrefix,
    const std::string &cacheDir,
    std::unordered_map<std::string, DwdStationMeta> &outMeta,
    std::vector<std::string> &outZipIds) {
    outMeta.clear();
    outZipIds.clear();

    const std::string metaPath =
        (fs::path(cacheDir) / "providers" / (cachePrefix + "_meta.txt"))
            .string();
    std::string metaText;
    if (!http_utils::httpGetCached(baseUrl + metaFile, metaPath,
                                   kMetaCacheTtlSec, metaText, 15L)) {
        return false;
    }

    std::istringstream mss(metaText);
    std::string line;
    int lineIdx = 0;
    while (std::getline(mss, line)) {
        if (++lineIdx <= 2 || line.size() < 40) continue;
        // Format: Stations_id von_datum bis_datum Stationshoehe geoBreite geoLaenge ...
        std::istringstream ls(line);
        std::string idStr, von, bis;
        double elev = 0.0, lat = 0.0, lon = 0.0;
        if (!(ls >> idStr >> von >> bis >> elev >> lat >> lon)) continue;
        if (idStr.size() < 5) {
            idStr.insert(0, 5 - idStr.size(), '0');
        }
        if (lat < 45.0 || lat > 57.0 || lon < 4.0 || lon > 17.0) continue;
        outMeta[idStr] = DwdStationMeta{idStr, lat, lon, elev};
    }

    const std::string idxPath =
        (fs::path(cacheDir) / "providers" / (cachePrefix + "_dir.html"))
            .string();
    std::string dirHtml;
    if (!http_utils::httpGetCached(baseUrl, idxPath, kObsCacheTtlSec, dirHtml,
                                   15L)) {
        return false;
    }

    size_t pos = 0;
    const std::string needle = "href=\"" + zipPrefix;
    while ((pos = dirHtml.find(needle, pos)) != std::string::npos) {
        pos += needle.size();
        const size_t endQ = dirHtml.find("_now.zip\"", pos);
        if (endQ == std::string::npos || endQ - pos != 5) continue;
        const std::string id5 = dirHtml.substr(pos, 5);
        if (outMeta.count(id5)) {
            outZipIds.push_back(id5);
        }
    }
    return !outZipIds.empty();
}

// ============================================================================
// 3. DWD Germany Direct 10-min Solar Pyranometers (~68 Official Stations)
// ============================================================================
class DwdSolar10MinProvider final : public IStationProvider {
  public:
    std::string name() const override { return "DWD-10min-Solar"; }
    GeoBounds bounds() const override { return {47.0, 55.3, 5.5, 15.5}; }
    ProviderTier providerTier() const override {
        return ProviderTier::StartupBackbone;
    }
    QualityTier qualityTier() const override {
        return QualityTier::ReferencePyranometer;
    }
    VarMask supportedVars() const override { return VarMask::SolarGhi; }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        const std::string baseUrl =
            "https://opendata.dwd.de/climate_environment/CDC/"
            "observations_germany/climate/10_minutes/solar/now/";

        std::unordered_map<std::string, DwdStationMeta> meta;
        std::vector<std::string> ids;
        if (!fetchDwdMetaAndZips(baseUrl,
                                 "zehn_now_sd_Beschreibung_Stationen.txt",
                                 "10minutenwerte_SOLAR_", "dwd_10m_solar",
                                 cacheDir, meta, ids)) {
            return false;
        }

        const int64_t nowUtc = static_cast<int64_t>(std::time(nullptr));
        std::atomic<size_t> nextIdx{0};
        std::mutex outMtx;
        const size_t numThreads = std::min<size_t>(8, ids.size());

        auto worker = [&]() {
            while (true) {
                const size_t i = nextIdx.fetch_add(1);
                if (i >= ids.size()) break;
                const std::string &id5 = ids[i];
                const auto &m = meta.at(id5);

                const std::string url =
                    baseUrl + "10minutenwerte_SOLAR_" + id5 + "_now.zip";
                const std::string cpath =
                    (fs::path(cacheDir) / "providers" / "dwd_solar_10m" /
                     (id5 + ".zip"))
                        .string();
                std::string zipBytes;
                if (!http_utils::httpGetCached(url, cpath, kObsCacheTtlSec,
                                               zipBytes, 12L)) {
                    continue;
                }

                std::string csvText;
                if (!extractFirstTextFromZip(zipBytes, csvText)) continue;

                // Scan from the end for the most recent valid GS_10 (col 4).
                // Header: STATIONS_ID;MESS_DATUM;QN;DS_10;GS_10;SD_10;LS_10;eor
                size_t endPos = csvText.size();
                while (endPos > 0) {
                    size_t nl = csvText.rfind('\n', endPos - 1);
                    size_t start = (nl == std::string::npos) ? 0 : nl + 1;
                    std::string_view line(csvText.data() + start,
                                          endPos - start);
                    while (!line.empty() &&
                           (line.back() == '\r' || line.back() == '\n')) {
                        line.remove_suffix(1);
                    }
                    if (!line.empty() &&
                        line.find("STATIONS_ID") == std::string_view::npos) {
                        auto cols = splitView(line, ';');
                        if (cols.size() >= 6) {
                            double gs10 = 0.0;
                            if (parseDoubleStrict(cols[4], gs10) &&
                                gs10 > -10.0 && gs10 < 120.0) {
                                const int64_t endUtc =
                                    parseDwdTimestamp(cols[1], nowUtc);
                                double wm2 = 0.0;
                                int64_t midUtc = endUtc;
                                // GS_10 is in J/cm^2 over 10 min = 10 kJ/m^2 per J/cm^2.
                                if (normalizeSolarWm2(gs10 * 10.0,
                                                      SolarUnit::KjM2, 600,
                                                      endUtc, wm2, midUtc)) {
                                    StationObs obs;
                                    obs.stationId = "DWD_SOL_" + id5;
                                    obs.latDeg = m.lat;
                                    obs.lonDeg = m.lon;
                                    obs.elevationM = m.elevM;
                                    obs.hasElevation = true;
                                    obs.timestampSec = midUtc;
                                    obs.solarTimestampSec = midUtc;
                                    obs.solarWm2 = wm2;
                                    obs.qualityTier =
                                        QualityTier::ReferencePyranometer;
                                    std::lock_guard<std::mutex> lk(outMtx);
                                    out.push_back(std::move(obs));
                                    break;
                                }
                            }
                        }
                    }
                    if (nl == std::string::npos) break;
                    endPos = nl;
                }
            }
        };

        std::vector<std::thread> threads;
        threads.reserve(numThreads);
        for (size_t i = 0; i < numThreads; ++i) threads.emplace_back(worker);
        for (auto &t : threads) t.join();

        return !out.empty();
    }
};

// ============================================================================
// 4. DWD Germany Direct 10-min Air Temp / Humidity / Pressure (~465 Stations)
// ============================================================================
class DwdAirTemp10MinProvider final : public IStationProvider {
  public:
    std::string name() const override { return "DWD-10min-AirTemp"; }
    GeoBounds bounds() const override { return {47.0, 55.3, 5.5, 15.5}; }
    ProviderTier providerTier() const override {
        return ProviderTier::RegionalLazy;
    }
    FetchMode fetchMode() const override { return FetchMode::StationCatalog; }
    QualityTier qualityTier() const override {
        return QualityTier::OfficialNMHS;
    }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::Humidity | VarMask::Pressure;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        return fetchSubset(nullptr, cacheDir, out);
    }

    bool fetchViewport(const GeoBounds &vp, const std::string &cacheDir,
                       std::vector<StationObs> &out) override {
        return fetchSubset(&vp, cacheDir, out);
    }

  private:
    bool fetchSubset(const GeoBounds *vpFilter, const std::string &cacheDir,
                     std::vector<StationObs> &out) {
        out.clear();
        const std::string baseUrl =
            "https://opendata.dwd.de/climate_environment/CDC/"
            "observations_germany/climate/10_minutes/air_temperature/now/";

        std::unordered_map<std::string, DwdStationMeta> meta;
        std::vector<std::string> ids;
        if (!fetchDwdMetaAndZips(baseUrl,
                                 "zehn_now_tu_Beschreibung_Stationen.txt",
                                 "10minutenwerte_TU_", "dwd_10m_tu", cacheDir,
                                 meta, ids)) {
            return false;
        }

        if (vpFilter) {
            std::vector<std::string> filtered;
            filtered.reserve(ids.size());
            for (const auto &id5 : ids) {
                const auto it = meta.find(id5);
                if (it == meta.end()) continue;
                if (it->second.lat >= vpFilter->minLat &&
                    it->second.lat <= vpFilter->maxLat &&
                    it->second.lon >= vpFilter->minLon &&
                    it->second.lon <= vpFilter->maxLon) {
                    filtered.push_back(id5);
                }
            }
            if (filtered.size() > 64) {
                std::vector<std::string> strided;
                strided.reserve(64);
                const size_t n = filtered.size();
                for (size_t k = 0; k < 64; ++k) {
                    strided.push_back(filtered[(k * n) / 64]);
                }
                filtered = std::move(strided);
            }
            ids = std::move(filtered);
        }
        if (ids.empty()) return false;

        const int64_t nowUtc = static_cast<int64_t>(std::time(nullptr));
        std::atomic<size_t> nextIdx{0};
        std::mutex outMtx;
        const size_t numThreads = std::min<size_t>(10, ids.size());

        auto worker = [&]() {
            while (true) {
                const size_t i = nextIdx.fetch_add(1);
                if (i >= ids.size()) break;
                const std::string &id5 = ids[i];
                const auto &m = meta.at(id5);

                const std::string url =
                    baseUrl + "10minutenwerte_TU_" + id5 + "_now.zip";
                const std::string cpath =
                    (fs::path(cacheDir) / "providers" / "dwd_tu_10m" /
                     (id5 + ".zip"))
                        .string();
                std::string zipBytes;
                if (!http_utils::httpGetCached(url, cpath, kObsCacheTtlSec,
                                               zipBytes, 6L)) {
                    continue;
                }

                std::string csvText;
                if (!extractFirstTextFromZip(zipBytes, csvText)) continue;

                // Header: STATIONS_ID;MESS_DATUM;QN;PP_10;TT_10;TM5_10;RF_10;TD_10;eor
                size_t endPos = csvText.size();
                while (endPos > 0) {
                    size_t nl = csvText.rfind('\n', endPos - 1);
                    size_t start = (nl == std::string::npos) ? 0 : nl + 1;
                    std::string_view line(csvText.data() + start,
                                          endPos - start);
                    while (!line.empty() &&
                           (line.back() == '\r' || line.back() == '\n')) {
                        line.remove_suffix(1);
                    }
                    if (!line.empty() &&
                        line.find("STATIONS_ID") == std::string_view::npos) {
                        auto cols = splitView(line, ';');
                        if (cols.size() >= 7) {
                            double tt = 0.0;
                            if (parseDoubleStrict(cols[4], tt) && tt > -60.0 &&
                                tt < 60.0) {
                                StationObs obs;
                                obs.stationId = "DWD_TU_" + id5;
                                obs.latDeg = m.lat;
                                obs.lonDeg = m.lon;
                                obs.elevationM = m.elevM;
                                obs.hasElevation = true;
                                obs.timestampSec =
                                    parseDwdTimestamp(cols[1], nowUtc);
                                obs.tempC = tt;
                                obs.qualityTier = QualityTier::OfficialNMHS;

                                double pp = 0.0;
                                if (parseDoubleStrict(cols[3], pp) &&
                                    pp >= 500.0 && pp <= 1100.0) {
                                    obs.pressureHpa = pp;
                                    obs.pressureRef = 2; // PressureRef::Station
                                }
                                double rf = 0.0;
                                if (parseDoubleStrict(cols[6], rf) &&
                                    rf >= 0.0 && rf <= 105.0) {
                                    obs.humidityPct = std::clamp(rf, 0.0, 100.0);
                                }

                                std::lock_guard<std::mutex> lk(outMtx);
                                out.push_back(std::move(obs));
                                break;
                            }
                        }
                    }
                    if (nl == std::string::npos) break;
                    endPos = nl;
                }
            }
        };

        std::vector<std::thread> threads;
        threads.reserve(numThreads);
        for (size_t i = 0; i < numThreads; ++i) threads.emplace_back(worker);
        for (auto &t : threads) t.join();

        return !out.empty();
    }
};

// ============================================================================
// 5. California CDEC (Temp + Wind + Solar Radiation ~780 Active Stations)
// ============================================================================
class CaliforniaCdecProvider final : public IStationProvider {
  public:
    std::string name() const override { return "California-CDEC"; }
    GeoBounds bounds() const override { return {32.0, 42.5, -125.0, -113.5}; }
    ProviderTier providerTier() const override {
        return ProviderTier::RegionalLazy;
    }
    QualityTier qualityTier() const override {
        return QualityTier::OfficialNMHS;
    }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::Wind | VarMask::SolarGhi;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();

        struct CdecMeta {
            double lat{0.0};
            double lon{0.0};
            double elevM{0.0};
        };
        std::unordered_map<std::string, CdecMeta> catalog;

        auto parseStaSearchHtml = [&](const std::string &html) {
            size_t pos = 0;
            const std::string marker = "staMeta?station_id=";
            while ((pos = html.find(marker, pos)) != std::string::npos) {
                pos += marker.size();
                size_t endId = html.find('\'', pos);
                if (endId == std::string::npos || endId - pos > 8) continue;
                const std::string sid = html.substr(pos, endId - pos);

                // Extract next 6 <td> cells: Name, River, County, Lon, Lat, Elev(ft).
                std::vector<std::string> cells;
                size_t scan = endId;
                for (int c = 0; c < 6; ++c) {
                    size_t td = html.find("<td", scan);
                    if (td == std::string::npos) break;
                    size_t gt = html.find('>', td);
                    size_t endTd = html.find("</td>", gt);
                    if (gt == std::string::npos || endTd == std::string::npos)
                        break;
                    cells.push_back(
                        trim(std::string_view(html.data() + gt + 1,
                                              endTd - (gt + 1))));
                    scan = endTd + 5;
                }
                if (cells.size() >= 6) {
                    double lon = 0.0, lat = 0.0;
                    if (parseDoubleStrict(cells[3], lon) &&
                        parseDoubleStrict(cells[4], lat) && lat >= 31.0 &&
                        lat <= 44.0 && lon <= -112.0 && lon >= -126.0) {
                        std::string elevStr = cells[5];
                        elevStr.erase(
                            std::remove(elevStr.begin(), elevStr.end(), ','),
                            elevStr.end());
                        double elevFt = 0.0;
                        parseDoubleStrict(elevStr, elevFt);
                        catalog[sid] = CdecMeta{lat, lon, elevFt * 0.3048};
                    }
                }
            }
        };

        // Load active Temp (sensor 4) and Solar (sensor 26) catalogs (cached 24h).
        for (int sensor : {4, 26}) {
            const std::string url =
                "https://cdec.water.ca.gov/dynamicapp/staSearch?sta=&"
                "sensor_chk=on&sensor=" +
                std::to_string(sensor) +
                "&collect=NONE+SPECIFIED&dur=&active=Y&lon1=&lon2=&lat1=&lat2=&"
                "elev1=-5&elev2=99000&nearby=&basin=NONE+SPECIFIED&"
                "hydro=NONE+SPECIFIED&county=NONE+SPECIFIED&agency_num=160&"
                "display=sta";
            const std::string cpath =
                (fs::path(cacheDir) / "providers" /
                 ("cdec_catalog_s" + std::to_string(sensor) + ".html"))
                    .string();
            std::string html;
            if (http_utils::httpGetCached(url, cpath, kMetaCacheTtlSec, html,
                                          15L)) {
                parseStaSearchHtml(html);
            }
        }
        if (catalog.empty()) return false;

        std::vector<std::string> allIds;
        allIds.reserve(catalog.size());
        for (const auto &[id, _] : catalog) allIds.push_back(id);
        std::sort(allIds.begin(), allIds.end());

        // Partition into batches of 60 stations.
        constexpr size_t kBatchSize = 60;
        std::vector<std::string> batches;
        for (size_t i = 0; i < allIds.size(); i += kBatchSize) {
            std::string b;
            for (size_t j = i; j < std::min(i + kBatchSize, allIds.size());
                 ++j) {
                if (!b.empty()) b.push_back(',');
                b += allIds[j];
            }
            batches.push_back(std::move(b));
        }

        const int64_t nowUtc = static_cast<int64_t>(std::time(nullptr));
        const std::string startDay = formatUtcDate(nowUtc - 86400, "%Y-%m-%d");
        const std::string endDay = formatUtcDate(nowUtc, "%Y-%m-%d");

        std::unordered_map<std::string, StationObs> byStation;
        std::mutex mapMtx;
        std::atomic<size_t> nextBatch{0};
        const size_t numThreads = std::min<size_t>(6, batches.size());

        auto worker = [&]() {
            while (true) {
                const size_t bi = nextBatch.fetch_add(1);
                if (bi >= batches.size()) break;

                const std::string url =
                    "https://cdec.water.ca.gov/dynamicapp/req/JSONDataServlet?"
                    "Stations=" +
                    batches[bi] +
                    "&SensorNums=4,9,26&dur_code=H&Start=" + startDay +
                    "&End=" + endDay;
                const std::string cpath =
                    (fs::path(cacheDir) / "providers" / "cdec" /
                     ("batch_" + std::to_string(bi) + ".json"))
                        .string();
                std::string body;
                if (!http_utils::httpGetCached(url, cpath, kObsCacheTtlSec,
                                               body, 18L)) {
                    continue;
                }

                mini_json::JsonValue root;
                if (!mini_json::parseJson(body, root) || !root.isArray()) {
                    continue;
                }

                // Keep latest valid reading per (stationId, sensorNum).
                struct LatestVals {
                    std::optional<double> tempC;
                    std::optional<double> windMs;
                    std::optional<double> solarWm2;
                    int64_t ts{0};
                    int64_t solarTs{0};
                };
                std::unordered_map<std::string, LatestVals> local;

                for (const auto &item : *root.asArray()) {
                    const auto *sidNode = item.field("stationId");
                    const auto *snumNode = item.field("SENSOR_NUM");
                    const auto *valNode = item.field("value");
                    if (!sidNode || !snumNode || !valNode || valNode->isNull()) {
                        continue;
                    }
                    const std::string &sid = sidNode->asString();
                    const int snum = static_cast<int>(snumNode->asInt64(-1));
                    const double val = valNode->asDouble(-9999.0);
                    if (!std::isfinite(val) || val <= -9000.0) continue;

                    int64_t ts = nowUtc;
                    if (const auto *dNode = item.field("obsDate")) {
                        // CDEC uses PST (UTC-8): "YYYY-MM-DD H:MM"
                        int yr = 0, mo = 0, dy = 0, hr = 0, mn = 0;
                        if (std::sscanf(dNode->asString().c_str(),
                                        "%d-%d-%d %d:%d", &yr, &mo, &dy, &hr,
                                        &mn) == 5) {
                            std::tm t{};
                            t.tm_year = yr - 1900;
                            t.tm_mon = mo - 1;
                            t.tm_mday = dy;
                            t.tm_hour = hr;
                            t.tm_min = mn;
                            const int64_t pst = timegmPortable(t);
                            if (pst > 0) {
                                // US Pacific DST: 2nd Sunday in March to 1st Sunday in November
                                auto dow = [](int y, int m, int d) {
                                    static constexpr int t_[] = {0, 3, 2, 5, 0, 3, 5, 1, 4, 6, 2, 4};
                                    if (m < 3) y -= 1;
                                    return (y + y / 4 - y / 100 + y / 400 + t_[m - 1] + d) % 7;
                                };
                                bool isDst = false;
                                if (mo > 3 && mo < 11) {
                                    isDst = true;
                                } else if (mo == 3) {
                                    const int firstSun = 1 + (7 - dow(yr, 3, 1)) % 7;
                                    const int secondSun = firstSun + 7;
                                    isDst = (dy > secondSun) || (dy == secondSun && hr >= 2);
                                } else if (mo == 11) {
                                    const int firstSun = 1 + (7 - dow(yr, 11, 1)) % 7;
                                    isDst = (dy < firstSun) || (dy == firstSun && hr < 2);
                                }
                                ts = pst + (isDst ? 7 : 8) * 3600;
                            }
                        }
                    }

                    auto &lv = local[sid];
                    if (ts > lv.ts) lv.ts = ts;
                    if (snum == 4 && val >= -40.0 && val <= 135.0) {
                        lv.tempC = (val - 32.0) * (5.0 / 9.0);
                    } else if (snum == 9 && val >= 0.0 && val <= 150.0) {
                        lv.windMs = val * 0.44704; // mph -> m/s
                    } else if (snum == 26 && val >= 0.0 && val <= 1600.0) {
                        double wm2 = 0.0;
                        int64_t midSec = ts;
                        if (normalizeSolarWm2(val, SolarUnit::Wm2, 3600, ts,
                                              wm2, midSec)) {
                            lv.solarWm2 = wm2;
                            lv.solarTs = midSec;
                        }
                    }
                }

                std::lock_guard<std::mutex> lk(mapMtx);
                for (auto &[sid, lv] : local) {
                    const auto it = catalog.find(sid);
                    if (it == catalog.end()) continue;
                    if (!lv.tempC.has_value() && !lv.windMs.has_value() &&
                        !lv.solarWm2.has_value()) {
                        continue;
                    }
                    auto &obs = byStation[sid];
                    obs.stationId = "CDEC_" + sid;
                    obs.latDeg = it->second.lat;
                    obs.lonDeg = it->second.lon;
                    obs.elevationM = it->second.elevM;
                    obs.hasElevation = true;
                    obs.timestampSec = (lv.ts > 0) ? lv.ts : nowUtc;
                    obs.qualityTier = QualityTier::OfficialNMHS;
                    if (lv.tempC.has_value()) obs.tempC = lv.tempC;
                    if (lv.windMs.has_value()) obs.windSpeedMs = lv.windMs;
                    if (lv.solarWm2.has_value()) {
                        obs.solarWm2 = lv.solarWm2;
                        if (lv.solarTs > 0) obs.solarTimestampSec = lv.solarTs;
                    }
                }
            }
        };

        std::vector<std::thread> threads;
        threads.reserve(numThreads);
        for (size_t i = 0; i < numThreads; ++i) threads.emplace_back(worker);
        for (auto &t : threads) t.join();

        out.reserve(byStation.size());
        for (auto &[_, obs] : byStation) out.push_back(std::move(obs));
        return !out.empty();
    }
};

// ============================================================================
// 6. OMIRL Liguria / ARPAL (Italy — Temp, Wind, Humidity, Pressure, Precip, Snow)
// ============================================================================
class OmirlLiguriaProvider final : public IStationProvider {
  public:
    std::string name() const override { return "OMIRL-Liguria"; }
    GeoBounds bounds() const override { return {43.6, 44.8, 7.4, 10.2}; }
    ProviderTier providerTier() const override {
        return ProviderTier::RegionalLazy;
    }
    QualityTier qualityTier() const override {
        return QualityTier::OfficialNMHS;
    }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::Wind | VarMask::Humidity |
               VarMask::Pressure | VarMask::Precip | VarMask::Snow;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();

        struct Endpoint {
            const char *path;
            int kind; // 0=Temp, 1=Wind, 2=RH, 3=Press, 4=Precip, 5=Snow
        };
        static const Endpoint kEndpoints[] = {
            {"Termo", 0},  {"Vento", 1},  {"Igro", 2},
            {"Press", 3},  {"Pluvio", 4}, {"Neve", 5},
        };

        const int64_t nowUtc = static_cast<int64_t>(std::time(nullptr));
        std::unordered_map<std::string, StationObs> byCode;

        for (const auto &ep : kEndpoints) {
            const std::string url =
                std::string("https://omirl.regione.liguria.it/Omirl/rest/"
                            "stations/") +
                ep.path;
            const std::string cpath =
                (fs::path(cacheDir) / "providers" /
                 (std::string("omirl_liguria_") + ep.path + ".json"))
                    .string();
            std::string body;
            if (!http_utils::httpGetCached(url, cpath, kObsCacheTtlSec, body,
                                           12L)) {
                continue;
            }

            mini_json::JsonValue root;
            if (!mini_json::parseJson(body, root) || !root.isArray()) continue;

            for (const auto &item : *root.asArray()) {
                const auto *codeNode = item.field("shortCode");
                const auto *latNode = item.field("lat");
                const auto *lonNode = item.field("lon");
                const auto *valNode = item.field("value");
                if (!codeNode || !latNode || !lonNode || !valNode ||
                    valNode->isNull()) {
                    continue;
                }
                const std::string &code = codeNode->asString();
                if (code.empty()) continue;
                const double lat = latNode->asDouble(0.0);
                const double lon = lonNode->asDouble(0.0);
                const double val = valNode->asDouble(-9999.0);
                if (!std::isfinite(lat) || !std::isfinite(lon) ||
                    !std::isfinite(val) || lat < 43.0 || lat > 45.5 ||
                    lon < 7.0 || lon > 11.0) {
                    continue;
                }

                auto &obs = byCode[code];
                if (obs.stationId.empty()) {
                    obs.stationId = "OMIRL_" + code;
                    obs.latDeg = lat;
                    obs.lonDeg = lon;
                    if (const auto *altNode = item.field("alt")) {
                        obs.elevationM = altNode->asDouble(0.0);
                        obs.hasElevation = true;
                    }
                    obs.timestampSec = nowUtc;
                    obs.qualityTier = QualityTier::OfficialNMHS;
                }
                if (const auto *refNode = item.field("refDate")) {
                    const int64_t ts = parseIsoUtc(refNode->asString(), nowUtc);
                    if (ts > obs.timestampSec || obs.timestampSec == nowUtc) {
                        obs.timestampSec = ts;
                    }
                }

                switch (ep.kind) {
                case 0:
                    if (val >= -40.0 && val <= 55.0) obs.tempC = val;
                    break;
                case 1:
                    if (val >= 0.0 && val <= 200.0) {
                        // OMIRL Vento value is in m/s.
                        obs.windSpeedMs = val;
                        if (const auto *incNode = item.field("increment")) {
                            const double dir = incNode->asDouble(-1.0);
                            if (dir >= 0.0 && dir <= 360.0) {
                                obs.windDirDeg = dir;
                            }
                        }
                    }
                    break;
                case 2:
                    if (val >= 0.0 && val <= 105.0) {
                        obs.humidityPct = std::clamp(val, 0.0, 100.0);
                    }
                    break;
                case 3:
                    if (val >= 800.0 && val <= 1100.0) obs.pressureHpa = val;
                    break;
                case 4:
                    if (val >= 0.0 && val <= 500.0) obs.precipMmH = val;
                    break;
                case 5:
                    if (val >= 0.0 && val <= 1000.0) obs.snowCm = val;
                    break;
                }
            }
        }

        out.reserve(byCode.size());
        for (auto &[_, obs] : byCode) {
            if (obs.tempC.has_value() || obs.windSpeedMs.has_value() ||
                obs.humidityPct.has_value() || obs.pressureHpa.has_value() ||
                obs.precipMmH.has_value() || obs.snowCm.has_value()) {
                out.push_back(std::move(obs));
            }
        }
        return !out.empty();
    }
};

// ============================================================================
// 7. Sensor.Community Global Bulk v2 (~7,300+ Outdoor Citizen IoT Stations)
//    Automatically CrowdQC-filtered by StationProviderPool!
// ============================================================================
class SensorCommunityGlobalBulkProvider final : public IStationProvider {
  public:
    std::string name() const override { return "Sensor.Community-Global"; }
    GeoBounds bounds() const override { return {-90.0, 90.0, -180.0, 180.0}; }
    bool isGlobal() const override { return true; }
    ProviderTier providerTier() const override {
        return ProviderTier::StartupBackbone;
    }
    QualityTier qualityTier() const override {
        return QualityTier::CitizenIoT;
    }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::Humidity | VarMask::Pressure;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        const std::string url =
            "https://data.sensor.community/static/v2/data.json";
        const std::string cpath =
            (fs::path(cacheDir) / "providers" / "sensor_community_v2_bulk.json")
                .string();

        std::string body;
        if (!http_utils::httpGetCached(url, cpath, kObsCacheTtlSec, body,
                                       25L)) {
            return false;
        }

        // Fast zero-allocation streaming scanner over the 8 MB JSON array:
        // avoids allocating millions of JsonValue DOM nodes.
        const int64_t nowUtc = static_cast<int64_t>(std::time(nullptr));
        std::unordered_map<int64_t, StationObs> byLoc;
        byLoc.reserve(8192);

        const size_t n = body.size();
        const char *p = body.data();

        auto findKeyInRange = [&](size_t start, size_t end,
                                  const char *key) -> size_t {
            const size_t klen = std::strlen(key);
            size_t pos = start;
            while (pos + klen < end) {
                const char *f =
                    static_cast<const char *>(std::memchr(p + pos, key[0], end - pos));
                if (!f) return std::string::npos;
                size_t idx = static_cast<size_t>(f - p);
                if (idx + klen <= end && std::memcmp(p + idx, key, klen) == 0) {
                    return idx + klen;
                }
                pos = idx + 1;
            }
            return std::string::npos;
        };

        auto readJsonNumberOrQuoted = [&](size_t pos, size_t end,
                                          double &val) -> bool {
            while (pos < end &&
                   (p[pos] == ' ' || p[pos] == ':' || p[pos] == '\t')) {
                ++pos;
            }
            if (pos >= end) return false;
            if (p[pos] == '"') ++pos;
            if (pos >= end || p[pos] == 'n') return false;
            char *ep = nullptr;
            const double d = std::strtod(p + pos, &ep);
            if (ep == p + pos || !std::isfinite(d)) return false;
            val = d;
            return true;
        };

        // Iterate top-level objects in the root JSON array.
        size_t i = 0;
        while (i < n && p[i] != '[') ++i;
        if (i >= n) return false;
        ++i;

        while (i < n) {
            while (i < n && p[i] != '{') ++i;
            if (i >= n) break;
            const size_t objStart = i;
            int depth = 0;
            bool inStr = false;
            while (i < n) {
                const char c = p[i];
                if (inStr) {
                    if (c == '\\') {
                        i += 2;
                        continue;
                    }
                    if (c == '"') inStr = false;
                } else {
                    if (c == '"') {
                        inStr = true;
                    } else if (c == '{') {
                        ++depth;
                    } else if (c == '}') {
                        --depth;
                        if (depth == 0) {
                            ++i;
                            break;
                        }
                    }
                }
                ++i;
            }
            const size_t objEnd = i;
            if (depth != 0) break;

            // Quick reject: skip records without temperature/humidity/pressure.
            const bool hasTemp =
                findKeyInRange(objStart, objEnd, "\"temperature\"") !=
                std::string::npos;
            const bool hasHum =
                findKeyInRange(objStart, objEnd, "\"humidity\"") !=
                std::string::npos;
            const bool hasPres =
                findKeyInRange(objStart, objEnd, "\"pressure\"") !=
                std::string::npos;
            if (!hasTemp && !hasHum && !hasPres) continue;

            // Locate "location":{...}
            const size_t locKey =
                findKeyInRange(objStart, objEnd, "\"location\"");
            if (locKey == std::string::npos) continue;
            size_t locEnd = locKey;
            while (locEnd < objEnd && p[locEnd] != '}') ++locEnd;
            if (locEnd >= objEnd) continue;

            double indoor = 0.0;
            const size_t inPos = findKeyInRange(locKey, locEnd, "\"indoor\"");
            if (inPos != std::string::npos &&
                readJsonNumberOrQuoted(inPos, locEnd, indoor) && indoor > 0.5) {
                continue; // Exclude indoor sensors!
            }

            double locIdD = 0.0, lat = 0.0, lon = 0.0, alt = 0.0;
            const size_t idPos = findKeyInRange(locKey, locEnd, "\"id\"");
            const size_t latPos =
                findKeyInRange(locKey, locEnd, "\"latitude\"");
            const size_t lonPos =
                findKeyInRange(locKey, locEnd, "\"longitude\"");
            if (idPos == std::string::npos || latPos == std::string::npos ||
                lonPos == std::string::npos) {
                continue;
            }
            if (!readJsonNumberOrQuoted(idPos, locEnd, locIdD) ||
                !readJsonNumberOrQuoted(latPos, locEnd, lat) ||
                !readJsonNumberOrQuoted(lonPos, locEnd, lon)) {
                continue;
            }
            if (lat < -90.0 || lat > 90.0 || lon < -180.0 || lon > 180.0 ||
                (std::abs(lat) < 0.01 && std::abs(lon) < 0.01)) {
                continue;
            }
            const size_t altPos =
                findKeyInRange(locKey, locEnd, "\"altitude\"");
            if (altPos != std::string::npos) {
                readJsonNumberOrQuoted(altPos, locEnd, alt);
            }

            int64_t ts = nowUtc;
            const size_t tsPos =
                findKeyInRange(objStart, objEnd, "\"timestamp\"");
            if (tsPos != std::string::npos) {
                size_t q1 = tsPos;
                while (q1 < objEnd && p[q1] != '"') ++q1;
                if (q1 + 20 < objEnd) {
                    ts = parseIsoUtc(std::string(p + q1 + 1, 19), nowUtc);
                }
            }

            // Scan "sensordatavalues":[...]
            const size_t svKey =
                findKeyInRange(objStart, objEnd, "\"sensordatavalues\"");
            if (svKey == std::string::npos) continue;
            size_t svPos = svKey;
            std::optional<double> tempC, humPct, presHpa;

            while (svPos < objEnd) {
                const size_t vPos =
                    findKeyInRange(svPos, objEnd, "\"value\"");
                if (vPos == std::string::npos) break;
                const size_t vtPos =
                    findKeyInRange(vPos, objEnd, "\"value_type\"");
                if (vtPos == std::string::npos) break;
                svPos = vtPos;

                double val = 0.0;
                if (!readJsonNumberOrQuoted(vPos, vtPos, val)) continue;

                size_t q1 = vtPos;
                while (q1 < objEnd && p[q1] != '"') ++q1;
                if (q1 >= objEnd) break;
                size_t q2 = q1 + 1;
                while (q2 < objEnd && p[q2] != '"') ++q2;
                if (q2 >= objEnd) break;

                std::string_view vtype(p + q1 + 1, q2 - (q1 + 1));
                if (vtype == "temperature" && val >= -45.0 && val <= 55.0) {
                    tempC = val;
                } else if (vtype == "humidity" && val >= 0.0 && val <= 100.0) {
                    humPct = val;
                } else if (vtype == "pressure" && val >= 50000.0 &&
                           val <= 110000.0) {
                    presHpa = val / 100.0;
                }
                svPos = q2 + 1;
            }

            if (!tempC.has_value() && !humPct.has_value() &&
                !presHpa.has_value()) {
                continue;
            }

            const int64_t locId = static_cast<int64_t>(locIdD);
            auto &obs = byLoc[locId];
            if (obs.stationId.empty()) {
                obs.stationId = "SC_" + std::to_string(locId);
                obs.latDeg = lat;
                obs.lonDeg = lon;
                obs.elevationM = alt;
                obs.hasElevation = true;
                obs.timestampSec = ts;
                obs.qualityTier = QualityTier::CitizenIoT;
            }
            if (ts > obs.timestampSec) obs.timestampSec = ts;
            if (tempC.has_value()) obs.tempC = tempC;
            if (humPct.has_value()) obs.humidityPct = humPct;
            if (presHpa.has_value()) {
                obs.pressureHpa = presHpa;
                obs.pressureRef = 2; // PressureRef::Station
            }
        }

        out.reserve(byLoc.size());
        for (auto &[_, obs] : byLoc) {
            if (obs.tempC.has_value() || obs.humidityPct.has_value() ||
                obs.pressureHpa.has_value()) {
                out.push_back(std::move(obs));
            }
        }
        return !out.empty();
    }
};

// ============================================================================
// 8. OpenSenseMap Global Outdoor Temperature (~2,300+ CrowdQC-Filtered Stations)
//    NOTE: Strictly does NOT ingest uncalibrated lux as solarWm2!
// ============================================================================
class OpenSenseMapGlobalProvider final : public IStationProvider {
  public:
    std::string name() const override { return "OpenSenseMap-Global"; }
    GeoBounds bounds() const override { return {-90.0, 90.0, -180.0, 180.0}; }
    bool isGlobal() const override { return true; }
    ProviderTier providerTier() const override {
        return ProviderTier::StartupBackbone;
    }
    QualityTier qualityTier() const override {
        return QualityTier::CitizenIoT;
    }
    VarMask supportedVars() const override { return VarMask::Temp; }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();

        const int64_t nowUtc = static_cast<int64_t>(std::time(nullptr));
        // Round from-date to 15-min boundary so disk cache key is stable.
        const int64_t fromUtc = ((nowUtc - 2700) / 900) * 900;
        const std::string fromIso =
            formatUtcDate(fromUtc, "%Y-%m-%dT%H:%M:%SZ");

        struct PhenomenonSpec {
            const char *queryParam;
            const char *cacheTag;
        };
        static const PhenomenonSpec kPhenomena[] = {
            {"Temperatur", "Temperatur"},
            {"Temperature", "Temperature"},
            {"Temp%C3%A9rature", "Temperature_fr"},
            {"Temperatura", "Temperatura"},
        };
        std::unordered_map<std::string, StationObs> bySensor;
        bySensor.reserve(4096);

        for (const auto &phen : kPhenomena) {
            const std::string url =
                std::string("https://api.opensensemap.org/boxes/data?"
                            "phenomenon=") +
                phen.queryParam + "&exposure=outdoor&from-date=" + fromIso +
                "&bbox=-180,-90,180,90&format=csv";
            const std::string cpath =
                (fs::path(cacheDir) / "providers" /
                 (std::string("opensensemap_") + phen.cacheTag + ".csv"))
                    .string();
            std::string csv;
            if (!http_utils::httpGetCached(url, cpath, kObsCacheTtlSec, csv,
                                           20L)) {
                continue;
            }

            // Format: sensorId,createdAt,value,lat,lon
            std::istringstream iss(csv);
            std::string line;
            bool first = true;
            while (std::getline(iss, line)) {
                if (!line.empty() && line.back() == '\r') line.pop_back();
                if (first) {
                    first = false;
                    continue;
                }
                if (line.empty()) continue;
                auto cols = splitView(line, ',');
                if (cols.size() < 5) continue;

                double val = 0.0, lat = 0.0, lon = 0.0;
                if (!parseDoubleStrict(cols[2], val) ||
                    !parseDoubleStrict(cols[3], lat) ||
                    !parseDoubleStrict(cols[4], lon)) {
                    continue;
                }
                if (val < -45.0 || val > 55.0 || lat < -90.0 || lat > 90.0 ||
                    lon < -180.0 || lon > 180.0 ||
                    (std::abs(lat) < 0.01 && std::abs(lon) < 0.01)) {
                    continue;
                }

                const std::string sid(cols[0]);
                const int64_t ts = parseIsoUtc(std::string(cols[1]), nowUtc);

                auto &obs = bySensor[sid];
                if (obs.stationId.empty() || ts >= obs.timestampSec) {
                    obs.stationId = "OSM_" + sid;
                    obs.latDeg = lat;
                    obs.lonDeg = lon;
                    obs.elevationM = 0.0;
                    obs.timestampSec = ts;
                    obs.tempC = val;
                    obs.qualityTier = QualityTier::CitizenIoT;
                }
            }
        }

        out.reserve(bySensor.size());
        for (auto &[_, obs] : bySensor) {
            out.push_back(std::move(obs));
        }
        return !out.empty();
    }
};

} // namespace

std::shared_ptr<IStationProvider> makeOpenSenseMapProvider() {
    return std::make_shared<OpenSenseMapGlobalProvider>();
}

void registerSolarAndDenseProviders(StationProviderPool &pool) {
    // 1. Reference Pyranometer & Official Solar Networks
    pool.addProvider(std::make_shared<NlrMidcSolarProvider>());
    pool.addProvider(std::make_shared<NoaaGmlErddapProvider>());
    pool.addProvider(std::make_shared<DwdSolar10MinProvider>());

    // 2. Dense Official Regional Networks
    pool.addProvider(std::make_shared<DwdAirTemp10MinProvider>());
    pool.addProvider(std::make_shared<CaliforniaCdecProvider>());
    pool.addProvider(std::make_shared<OmirlLiguriaProvider>());

    // 3. Global CrowdQC-Filtered Citizen IoT Bulk Networks
    pool.addProvider(std::make_shared<SensorCommunityGlobalBulkProvider>());
    pool.addProvider(std::make_shared<OpenSenseMapGlobalProvider>());
}
