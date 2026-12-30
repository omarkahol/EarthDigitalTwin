#include "global_extra_providers.hpp"

#include "http_utils.hpp"
#include "mini_json.hpp"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <memory>
#include <mutex>
#include <sstream>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

namespace fs = std::filesystem;

namespace {

constexpr int kLiveTtlSec = 15 * 60;
constexpr int kMetadataTtlSec = 24 * 3600;
constexpr double kKnotsToMs = 0.514444;
constexpr double kFeetToMeters = 0.3048;

std::string trimStr(const std::string &s) {
    size_t a = 0;
    while (a < s.size() &&
           std::isspace(static_cast<unsigned char>(s[a]))) {
        ++a;
    }
    size_t b = s.size();
    while (b > a &&
           std::isspace(static_cast<unsigned char>(s[b - 1]))) {
        --b;
    }
    return s.substr(a, b - a);
}

bool parseDoubleStrict(const std::string &s, double &out) {
    const std::string t = trimStr(s);
    if (t.empty()) return false;
    char *end = nullptr;
    const double v = std::strtod(t.c_str(), &end);
    if (end == t.c_str() || !std::isfinite(v)) return false;
    out = v;
    return true;
}

int64_t timegmUtc(std::tm &tmUtc) {
#if defined(_WIN32)
    return static_cast<int64_t>(_mkgmtime(&tmUtc));
#else
    return static_cast<int64_t>(timegm(&tmUtc));
#endif
}

// Parses ISO-8601 timestamps like:
//   2026-12-26T21:40:00Z
//   2026-12-26T21:40:00.000
//   2026-12-27T06:30:00+09:00
//   2026-12-26 21:40:00
// `defaultOffsetSec` is subtracted if no explicit timezone suffix is present.
int64_t parseIso8601Utc(const std::string &iso, int defaultOffsetSec = 0) {
    if (iso.size() < 16) return 0;
    int Y = 0, M = 0, D = 0, h = 0, m = 0, s = 0;
    int matched = std::sscanf(iso.c_str(), "%d-%d-%d%*c%d:%d:%d",
                              &Y, &M, &D, &h, &m, &s);
    if (matched < 5) return 0;
    if (matched == 5) s = 0;
    if (Y < 1970 || M < 1 || M > 12 || D < 1 || D > 31) return 0;

    std::tm tm{};
    tm.tm_year = Y - 1900;
    tm.tm_mon = M - 1;
    tm.tm_mday = D;
    tm.tm_hour = h;
    tm.tm_min = m;
    tm.tm_sec = s;
    int64_t utc = timegmUtc(tm);

    // Check timezone suffix after time part (index >= 16)
    bool hasTz = false;
    int tzOffsetSec = 0;
    for (size_t i = 16; i < iso.size(); ++i) {
        const char c = iso[i];
        if (c == 'Z' || c == 'z') {
            hasTz = true;
            tzOffsetSec = 0;
            break;
        }
        if (c == '+' || c == '-') {
            int tzh = 0, tzm = 0;
            if (std::sscanf(iso.c_str() + i + 1, "%d:%d", &tzh, &tzm) >= 1) {
                hasTz = true;
                tzOffsetSec = (c == '+' ? 1 : -1) * (tzh * 3600 + tzm * 60);
            }
            break;
        }
    }
    utc -= hasTz ? tzOffsetSec : defaultOffsetSec;
    return utc;
}

int64_t nowUtcSec() {
    return static_cast<int64_t>(std::time(nullptr));
}

bool validLatLon(double lat, double lon) {
    if (!std::isfinite(lat) || !std::isfinite(lon)) return false;
    if (lat < -90.0 || lat > 90.0 || lon < -180.0 || lon > 180.0) return false;
    if (std::abs(lat) < 1e-6 && std::abs(lon) < 1e-6) return false;
    return true;
}

std::vector<std::string> splitCsvLine(const std::string &line) {
    std::vector<std::string> cols;
    std::string cur;
    bool inQuotes = false;
    for (size_t i = 0; i < line.size(); ++i) {
        const char c = line[i];
        if (c == '"') {
            inQuotes = !inQuotes;
        } else if (c == ',' && !inQuotes) {
            cols.push_back(cur);
            cur.clear();
        } else if (c != '\r') {
            cur.push_back(c);
        }
    }
    cols.push_back(cur);
    return cols;
}

std::optional<double> compassToDeg(const std::string &dirRaw) {
    std::string d;
    for (char c : dirRaw) {
        if (!std::isspace(static_cast<unsigned char>(c))) {
            d.push_back(static_cast<char>(std::tolower(static_cast<unsigned char>(c))));
        }
    }
    static const std::unordered_map<std::string, double> kMap = {
        {"n", 0.0}, {"north", 0.0},
        {"nne", 22.5}, {"northnortheast", 22.5},
        {"ne", 45.0}, {"northeast", 45.0},
        {"ene", 67.5}, {"eastnortheast", 67.5},
        {"e", 90.0}, {"east", 90.0},
        {"ese", 112.5}, {"eastsoutheast", 112.5},
        {"se", 135.0}, {"southeast", 135.0},
        {"sse", 157.5}, {"southsoutheast", 157.5},
        {"s", 180.0}, {"south", 180.0},
        {"ssw", 202.5}, {"southsouthwest", 202.5},
        {"sw", 225.0}, {"southwest", 225.0},
        {"wsw", 247.5}, {"westsouthwest", 247.5},
        {"w", 270.0}, {"west", 270.0},
        {"wnw", 292.5}, {"westnorthwest", 292.5},
        {"nw", 315.0}, {"northwest", 315.0},
        {"nnw", 337.5}, {"northnorthwest", 337.5},
    };
    const auto it = kMap.find(d);
    if (it != kMap.end()) return it->second;
    return std::nullopt;
}

// Bounded parallel helper for small lists of fetches
template <typename Func>
void runBoundedParallel(size_t count, size_t maxThreads, Func &&fn) {
    if (count == 0) return;
    const size_t nThreads = std::min(count, std::max<size_t>(1, maxThreads));
    if (nThreads == 1) {
        for (size_t i = 0; i < count; ++i) fn(i);
        return;
    }
    std::atomic<size_t> nextIdx{0};
    std::vector<std::thread> workers;
    workers.reserve(nThreads);
    for (size_t t = 0; t < nThreads; ++t) {
        workers.emplace_back([&]() {
            while (true) {
                const size_t idx = nextIdx.fetch_add(1, std::memory_order_relaxed);
                if (idx >= count) break;
                fn(idx);
            }
        });
    }
    for (auto &w : workers) w.join();
}

// ============================================================================
// 1. NOAA GML SURFRAD + SOLRAD (1-min BSRN-grade ReferencePyranometer)
// ============================================================================
class NoaaGmlRadiationProvider final : public IStationProvider {
  public:
    std::string name() const override { return "NOAA-GML-SURFRAD-SOLRAD"; }
    GeoBounds bounds() const override { return GeoBounds{24.0, 50.0, -126.0, -66.0}; }
    bool isGlobal() const override { return false; }
    ProviderTier providerTier() const override { return ProviderTier::StartupBackbone; }
    QualityTier qualityTier() const override { return QualityTier::ReferencePyranometer; }
    VarMask supportedVars() const override {
        return VarMask::SolarGhi | VarMask::Temp | VarMask::Wind |
               VarMask::Humidity | VarMask::Pressure;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        struct Site {
            const char *code;
            bool isSurfrad;
        };
        static const std::vector<Site> kSites = {
            // Active SURFRAD (8 sites: Solar GHI + Temp + RH + Wind + Pressure)
            {"bon", true}, {"dra", true}, {"fpk", true}, {"gwn", true},
            {"inl", true}, {"psu", true}, {"sxf", true}, {"tbl", true},
            // Active SOLRAD (7 sites: Solar GHI)
            {"abq", false}, {"bis", false}, {"hnx", false}, {"msn", false},
            {"sea", false}, {"slc", false}, {"ste", false},
        };

        const int64_t nowSec = nowUtcSec();
        auto makeDateTag = [](int64_t utcSec) -> std::string {
            std::time_t tt = static_cast<std::time_t>(utcSec);
            std::tm tmUtc{};
#if defined(_WIN32)
            gmtime_s(&tmUtc, &tt);
#else
            gmtime_r(&tt, &tmUtc);
#endif
            char buf[16];
            std::snprintf(buf, sizeof(buf), "%02d%03d",
                          (tmUtc.tm_year + 1900) % 100, tmUtc.tm_yday + 1);
            return std::string(buf);
        };

        const std::string todayTag = makeDateTag(nowSec);
        const std::string yestTag = makeDateTag(nowSec - 86400);

        std::vector<std::optional<StationObs>> results(kSites.size());
        runBoundedParallel(kSites.size(), 5, [&](size_t i) {
            const auto &site = kSites[i];
            const char *netDir = site.isSurfrad ? "surfrad" : "solrad";

            std::string body;
            for (const std::string &tag : {todayTag, yestTag}) {
                const std::string url =
                    std::string("https://gml.noaa.gov/aftp/data/radiation/") +
                    netDir + "/realtime/" + site.code + "/" + site.code + tag + ".dat";
                const std::string cachePath =
                    (fs::path(cacheDir) / "gml_rad" /
                     (std::string(site.code) + "_" + tag + ".dat"))
                        .string();
                if (http_utils::httpGetCached(url, cachePath, kLiveTtlSec, body, 18L) &&
                    !body.empty()) {
                    break;
                }
                body.clear();
            }
            if (body.empty()) return;

            StationObs obs;
            if (parseGmlDat(body, site.code, site.isSurfrad, obs)) {
                results[i] = std::move(obs);
            }
        });

        size_t added = 0;
        for (auto &r : results) {
            if (r.has_value()) {
                out.push_back(std::move(*r));
                ++added;
            }
        }
        return added > 0;
    }

  private:
    static bool parseGmlDat(const std::string &body, const char *code,
                            bool isSurfrad, StationObs &obs) {
        // Split into lines (keep header line 2 + last ~20 lines)
        std::vector<std::string> lines;
        {
            std::istringstream iss(body);
            std::string line;
            while (std::getline(iss, line)) {
                if (!line.empty() && line.back() == '\r') line.pop_back();
                if (!line.empty()) lines.push_back(std::move(line));
            }
        }
        if (lines.size() < 3) return false;

        // Line 1 (0-indexed): "   40.05  -88.37  213 m version 1"
        double lat = 0.0, lon = 0.0, elev = 0.0;
        {
            std::istringstream lss(lines[1]);
            if (!(lss >> lat >> lon >> elev)) return false;
        }
        if (!validLatLon(lat, lon)) return false;

        // Scan backwards for latest valid record (up to last 30 minutes)
        const size_t minRow = (lines.size() > 32) ? (lines.size() - 30) : 2;
        for (size_t r = lines.size(); r-- > minRow;) {
            std::istringstream rss(lines[r]);
            std::vector<double> cols;
            cols.reserve(48);
            double v = 0.0;
            while (rss >> v) cols.push_back(v);

            const size_t minCols = isSurfrad ? 48 : 10;
            if (cols.size() < minCols) continue;

            const int year = static_cast<int>(cols[0]);
            const int month = static_cast<int>(cols[2]);
            const int day = static_cast<int>(cols[3]);
            const int hour = static_cast<int>(cols[4]);
            const int minute = static_cast<int>(cols[5]);
            if (year < 2000 || month < 1 || month > 12 || day < 1 || day > 31) continue;

            std::tm tm{};
            tm.tm_year = year - 1900;
            tm.tm_mon = month - 1;
            tm.tm_mday = day;
            tm.tm_hour = hour;
            tm.tm_min = minute;
            tm.tm_sec = 0;
            const int64_t ts = timegmUtc(tm);

            StationObs cand;
            cand.stationId = std::string(isSurfrad ? "SURFRAD:" : "SOLRAD:") + code;
            cand.latDeg = lat;
            cand.lonDeg = lon;
            cand.elevationM = elev;
            cand.hasElevation = true;
            cand.timestampSec = ts;
            cand.qualityTier = QualityTier::ReferencePyranometer;

            // Col 8: dw_solar / dw_psp (W/m^2), Col 9: QC flag (0 = good)
            if (cols[9] == 0.0 && cols[8] > -100.0 && cols[8] < 2000.0) {
                double wm2 = 0.0;
                int64_t midTs = ts;
                if (normalizeSolarWm2(cols[8], SolarUnit::Wm2, 60, ts, wm2, midTs)) {
                    cand.solarWm2 = wm2;
                    cand.solarTimestampSec = midTs;
                }
            }

            if (isSurfrad) {
                if (cols[39] == 0.0 && cols[38] > -80.0 && cols[38] < 70.0) {
                    cand.tempC = cols[38];
                }
                if (cols[41] == 0.0 && cols[40] >= 0.0 && cols[40] <= 100.0) {
                    cand.humidityPct = cols[40];
                }
                if (cols[43] == 0.0 && cols[42] >= 0.0 && cols[42] <= 120.0) {
                    cand.windSpeedMs = cols[42];
                }
                if (cols[45] == 0.0 && cols[44] >= 0.0 && cols[44] <= 360.0) {
                    cand.windDirDeg = cols[44];
                }
                if (cols[47] == 0.0 && cols[46] >= 500.0 && cols[46] <= 1100.0) {
                    cand.pressureHpa = cols[46];
                    cand.pressureRef = 2; // PressureRef::Station
                }
            }

            if (cand.solarWm2.has_value() || cand.tempC.has_value() ||
                cand.windSpeedMs.has_value() || cand.humidityPct.has_value() ||
                cand.pressureHpa.has_value()) {
                obs = std::move(cand);
                return true;
            }
        }
        return false;
    }
};

// ============================================================================
// 2. US IEM Regional DOT RWIS Clusters + ISUSM Solar + Mexico ASOS
// ============================================================================
class IemNetworkClusterProvider final : public IStationProvider {
  public:
    IemNetworkClusterProvider(std::string providerName, GeoBounds regionBounds,
                              std::vector<std::string> networks, VarMask vars,
                              QualityTier qt = QualityTier::OfficialNMHS)
        : name_(std::move(providerName)),
          bounds_(regionBounds),
          networks_(std::move(networks)),
          vars_(vars),
          qt_(qt) {}

    std::string name() const override { return name_; }
    GeoBounds bounds() const override { return bounds_; }
    bool isGlobal() const override { return false; }
    ProviderTier providerTier() const override { return ProviderTier::RegionalLazy; }
    QualityTier qualityTier() const override { return qt_; }
    VarMask supportedVars() const override { return vars_; }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        std::vector<std::vector<StationObs>> perNet(networks_.size());
        runBoundedParallel(networks_.size(), 4, [&](size_t i) {
            const std::string &net = networks_[i];
            const std::string url =
                "https://mesonet.agron.iastate.edu/api/1/currents.json?network=" + net;
            const std::string cachePath =
                (fs::path(cacheDir) / "iem_extra" / (net + ".json")).string();
            std::string body;
            if (!http_utils::httpGetCached(url, cachePath, kLiveTtlSec, body, 20L)) {
                return;
            }
            mini_json::JsonValue root;
            if (!mini_json::parseJson(body, root)) return;
            const auto *dataVal = root.field("data");
            if (!dataVal || !dataVal->isArray()) return;

            auto &dst = perNet[i];
            for (const auto &row : *dataVal->asArray()) {
                if (!row.isObject()) continue;
                const auto *stnV = row.field("station");
                const auto *latV = row.field("lat");
                const auto *lonV = row.field("lon");
                if (!stnV || !latV || !lonV || !stnV->isString() ||
                    latV->isNull() || lonV->isNull()) {
                    continue;
                }
                const double lat = latV->asDouble(NAN);
                const double lon = lonV->asDouble(NAN);
                if (!validLatLon(lat, lon)) continue;

                StationObs obs;
                obs.stationId = "IEM:" + net + ":" + stnV->asString();
                obs.latDeg = lat;
                obs.lonDeg = lon;
                obs.qualityTier = qt_;

                if (const auto *elevV = row.field("elev"); elevV && !elevV->isNull()) {
                    const double e = elevV->asDouble(NAN);
                    if (std::isfinite(e) && e > -500.0 && e < 9000.0) {
                        obs.elevationM = e;
                        obs.hasElevation = true;
                    }
                }
                if (const auto *tsV = row.field("utc_valid"); tsV && tsV->isString()) {
                    obs.timestampSec = parseIso8601Utc(tsV->asString(), 0);
                }
                if (obs.timestampSec <= 0) obs.timestampSec = nowUtcSec();

                if (const auto *tmpV = row.field("tmpf"); tmpV && !tmpV->isNull()) {
                    const double f = tmpV->asDouble(NAN);
                    if (std::isfinite(f)) {
                        const double c = (f - 32.0) * (5.0 / 9.0);
                        if (c >= -80.0 && c <= 65.0) obs.tempC = c;
                    }
                }
                if (const auto *skntV = row.field("sknt"); skntV && !skntV->isNull()) {
                    const double kt = skntV->asDouble(NAN);
                    if (std::isfinite(kt) && kt >= 0.0 && kt <= 220.0) {
                        obs.windSpeedMs = kt * kKnotsToMs;
                    }
                }
                if (const auto *drctV = row.field("drct"); drctV && !drctV->isNull()) {
                    const double deg = drctV->asDouble(NAN);
                    if (std::isfinite(deg) && deg >= 0.0 && deg <= 360.0) {
                        obs.windDirDeg = deg;
                    }
                }
                if (const auto *rhV = row.field("relh"); rhV && !rhV->isNull()) {
                    const double rh = rhV->asDouble(NAN);
                    if (std::isfinite(rh) && rh >= 0.0 && rh <= 100.0) {
                        obs.humidityPct = rh;
                    }
                }
                if (const auto *mslpV = row.field("mslp"); mslpV && !mslpV->isNull()) {
                    const double p = mslpV->asDouble(NAN);
                    if (std::isfinite(p) && p >= 800.0 && p <= 1100.0) {
                        obs.pressureHpa = p;
                        obs.pressureRef = 1; // PressureRef::Mslp
                    }
                }
                if (const auto *sradV = row.field("srad"); sradV && !sradV->isNull()) {
                    const double sr = sradV->asDouble(NAN);
                    double wm2 = 0.0;
                    int64_t midTs = obs.timestampSec;
                    if (normalizeSolarWm2(sr, SolarUnit::Wm2, 60, obs.timestampSec,
                                          wm2, midTs)) {
                        obs.solarWm2 = wm2;
                        obs.solarTimestampSec = midTs;
                    }
                }

                if (obs.tempC.has_value() || obs.windSpeedMs.has_value() ||
                    obs.solarWm2.has_value() || obs.humidityPct.has_value() ||
                    obs.pressureHpa.has_value()) {
                    dst.push_back(std::move(obs));
                }
            }
        });

        size_t added = 0;
        for (auto &vec : perNet) {
            for (auto &obs : vec) {
                out.push_back(std::move(obs));
                ++added;
            }
        }
        return added > 0;
    }

  private:
    std::string name_;
    GeoBounds bounds_;
    std::vector<std::string> networks_;
    VarMask vars_;
    QualityTier qt_;
};

// ============================================================================
// 3. Texas TexMesonet (Temp + Solar GHI + Wind, 131 stations)
// ============================================================================
class TexMesonetProvider final : public IStationProvider {
  public:
    std::string name() const override { return "Texas-TexMesonet"; }
    GeoBounds bounds() const override { return GeoBounds{25.5, 36.8, -106.8, -93.3}; }
    ProviderTier providerTier() const override { return ProviderTier::RegionalLazy; }
    QualityTier qualityTier() const override { return QualityTier::OfficialNMHS; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::SolarGhi | VarMask::Wind |
               VarMask::Humidity | VarMask::Pressure;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        const std::string url = "https://www.texmesonet.org/api/CurrentData";
        const std::string cachePath =
            (fs::path(cacheDir) / "texmesonet" / "current.json").string();
        std::string body;
        if (!http_utils::httpGetCached(url, cachePath, kLiveTtlSec, body, 20L)) {
            return false;
        }
        mini_json::JsonValue root;
        if (!mini_json::parseJson(body, root)) return false;
        const auto *dataVal = root.field("data");
        if (!dataVal || !dataVal->isArray()) return false;

        size_t added = 0;
        for (const auto &row : *dataVal->asArray()) {
            if (!row.isObject()) continue;
            const auto *latV = row.field("latitude");
            const auto *lonV = row.field("longitude");
            if (!latV || !lonV || latV->isNull() || lonV->isNull()) continue;
            const double lat = latV->asDouble(NAN);
            const double lon = lonV->asDouble(NAN);
            if (!validLatLon(lat, lon)) continue;

            std::string sid;
            if (const auto *dId = row.field("displayId"); dId && dId->isString() &&
                !dId->asString().empty()) {
                sid = dId->asString();
            } else if (const auto *sId = row.field("stationId"); sId && !sId->isNull()) {
                sid = std::to_string(sId->asInt64(0));
            }
            if (sid.empty()) continue;

            StationObs obs;
            obs.stationId = "TEXMESO:" + sid;
            obs.latDeg = lat;
            obs.lonDeg = lon;
            obs.qualityTier = QualityTier::OfficialNMHS;

            if (const auto *elV = row.field("elevation"); elV && !elV->isNull()) {
                const double ft = elV->asDouble(NAN);
                if (std::isfinite(ft) && ft > -500.0 && ft < 15000.0) {
                    obs.elevationM = ft * kFeetToMeters;
                    obs.hasElevation = true;
                }
            }
            if (const auto *tsV = row.field("recordedTime"); tsV && tsV->isString()) {
                obs.timestampSec = parseIso8601Utc(tsV->asString(), 0);
            }
            if (obs.timestampSec <= 0) obs.timestampSec = nowUtcSec();

            if (const auto *tV = row.field("airTemp"); tV && !tV->isNull()) {
                const double t = tV->asDouble(NAN);
                if (std::isfinite(t) && t >= -50.0 && t <= 65.0) obs.tempC = t;
            }
            if (const auto *sV = row.field("solarRadiation"); sV && !sV->isNull()) {
                const double sr = sV->asDouble(NAN);
                double wm2 = 0.0;
                int64_t midTs = obs.timestampSec;
                if (normalizeSolarWm2(sr, SolarUnit::Wm2, 300, obs.timestampSec,
                                      wm2, midTs)) {
                    obs.solarWm2 = wm2;
                    obs.solarTimestampSec = midTs;
                }
            }
            if (const auto *wV = row.field("windSpeed"); wV && !wV->isNull()) {
                const double ws = wV->asDouble(NAN);
                if (std::isfinite(ws) && ws >= 0.0 && ws <= 120.0) obs.windSpeedMs = ws;
            }
            if (const auto *wdV = row.field("windDirection"); wdV && !wdV->isNull()) {
                const double wd = wdV->asDouble(NAN);
                if (std::isfinite(wd) && wd >= 0.0 && wd <= 360.0) obs.windDirDeg = wd;
            }
            if (const auto *rhV = row.field("humidity"); rhV && !rhV->isNull()) {
                const double rh = rhV->asDouble(NAN);
                if (std::isfinite(rh) && rh >= 0.0 && rh <= 100.0) obs.humidityPct = rh;
            }
            if (const auto *pV = row.field("airPressure"); pV && !pV->isNull()) {
                const double p = pV->asDouble(NAN);
                if (std::isfinite(p) && p >= 600.0 && p <= 1100.0) {
                    obs.pressureHpa = p;
                    obs.pressureRef = 2; // PressureRef::Station
                }
            }

            if (obs.tempC.has_value() || obs.solarWm2.has_value() ||
                obs.windSpeedMs.has_value() || obs.humidityPct.has_value() ||
                obs.pressureHpa.has_value()) {
                out.push_back(std::move(obs));
                ++added;
            }
        }
        return added > 0;
    }
};

// ============================================================================
// 4. Japan JMA AMeDAS (1,286 station table, ~916 active Temp + Wind)
// ============================================================================
class JmaAmedasProvider final : public IStationProvider {
  public:
    std::string name() const override { return "Japan-JMA-AMeDAS"; }
    GeoBounds bounds() const override { return GeoBounds{20.0, 46.0, 122.0, 154.5}; }
    ProviderTier providerTier() const override { return ProviderTier::RegionalLazy; }
    QualityTier qualityTier() const override { return QualityTier::OfficialNMHS; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::Wind | VarMask::Humidity | VarMask::Pressure;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        // 1. Station catalog (24h TTL)
        std::string tableBody;
        const std::string tableCache =
            (fs::path(cacheDir) / "jma_amedas" / "amedastable.json").string();
        if (!http_utils::httpGetCached(
                "https://www.jma.go.jp/bosai/amedas/const/amedastable.json",
                tableCache, kMetadataTtlSec, tableBody, 20L)) {
            return false;
        }
        mini_json::JsonValue tableJson;
        if (!mini_json::parseJson(tableBody, tableJson) || !tableJson.isObject()) {
            return false;
        }

        // 2. Latest timestamp (10-min TTL)
        std::string latestTimeStr;
        const std::string timeCache =
            (fs::path(cacheDir) / "jma_amedas" / "latest_time.txt").string();
        if (!http_utils::httpGetCached(
                "https://www.jma.go.jp/bosai/amedas/data/latest_time.txt",
                timeCache, 600, latestTimeStr, 15L)) {
            return false;
        }
        latestTimeStr = trimStr(latestTimeStr);
        int Y = 0, M = 0, D = 0, h = 0, m = 0, s = 0;
        if (std::sscanf(latestTimeStr.c_str(), "%d-%d-%dT%d:%d:%d",
                        &Y, &M, &D, &h, &m, &s) < 6) {
            return false;
        }
        char tsDigits[32];
        std::snprintf(tsDigits, sizeof(tsDigits), "%04d%02d%02d%02d%02d%02d",
                      Y, M, D, h, m, s);
        const int64_t obsTs = parseIso8601Utc(latestTimeStr, 9 * 3600);

        // 3. Observation map snapshot (15-min TTL)
        std::string obsBody;
        const std::string obsUrl =
            std::string("https://www.jma.go.jp/bosai/amedas/data/map/") +
            tsDigits + ".json";
        const std::string obsCache =
            (fs::path(cacheDir) / "jma_amedas" /
             (std::string("map_") + tsDigits + ".json"))
                .string();
        if (!http_utils::httpGetCached(obsUrl, obsCache, kLiveTtlSec, obsBody, 20L)) {
            return false;
        }
        mini_json::JsonValue obsJson;
        if (!mini_json::parseJson(obsBody, obsJson) || !obsJson.isObject()) {
            return false;
        }

        const auto *tableObj = tableJson.asObject();
        const auto *obsObj = obsJson.asObject();
        size_t added = 0;

        for (const auto &[stnId, rec] : *obsObj) {
            if (!rec.isObject()) continue;
            const auto metaIt = tableObj->find(stnId);
            if (metaIt == tableObj->end() || !metaIt->second.isObject()) continue;
            const auto &meta = metaIt->second;

            const auto *latArr = meta.field("lat") ? meta.field("lat")->asArray() : nullptr;
            const auto *lonArr = meta.field("lon") ? meta.field("lon")->asArray() : nullptr;
            if (!latArr || !lonArr || latArr->size() < 2 || lonArr->size() < 2) continue;

            const double lat = (*latArr)[0].asDouble(NAN) + (*latArr)[1].asDouble(NAN) / 60.0;
            const double lon = (*lonArr)[0].asDouble(NAN) + (*lonArr)[1].asDouble(NAN) / 60.0;
            if (!validLatLon(lat, lon)) continue;

            StationObs obs;
            obs.stationId = "JMA:" + stnId;
            obs.latDeg = lat;
            obs.lonDeg = lon;
            if (const auto *altV = meta.field("alt"); altV && !altV->isNull()) {
                obs.elevationM = altV->asDouble(0.0);
                obs.hasElevation = true;
            }
            obs.timestampSec = (obsTs > 0) ? obsTs : nowUtcSec();
            obs.qualityTier = QualityTier::OfficialNMHS;

            auto readQcVal = [&](const char *key, double &valOut) -> bool {
                const auto *v = rec.field(key);
                if (!v || !v->isArray()) return false;
                const auto *arr = v->asArray();
                if (arr->size() < 2 || (*arr)[0].isNull() || (*arr)[1].isNull()) {
                    return false;
                }
                if ((*arr)[1].asInt64(-1) != 0) return false; // QC 0 = normal
                const double x = (*arr)[0].asDouble(NAN);
                if (!std::isfinite(x)) return false;
                valOut = x;
                return true;
            };

            double val = 0.0;
            if (readQcVal("temp", val) && val >= -50.0 && val <= 60.0) {
                obs.tempC = val;
            }
            if (readQcVal("wind", val) && val >= 0.0 && val <= 120.0) {
                obs.windSpeedMs = val;
            }
            if (readQcVal("windDirection", val)) {
                const int code = static_cast<int>(std::llround(val));
                if (code >= 1 && code <= 16) {
                    obs.windDirDeg = std::fmod(code * 22.5, 360.0);
                }
            }
            if (readQcVal("humidity", val) && val >= 0.0 && val <= 100.0) {
                obs.humidityPct = val;
            }
            if (readQcVal("normalPressure", val) && val >= 850.0 && val <= 1080.0) {
                obs.pressureHpa = val;
                obs.pressureRef = 1; // PressureRef::Mslp
            } else if (readQcVal("pressure", val) && val >= 600.0 && val <= 1080.0) {
                obs.pressureHpa = val;
                obs.pressureRef = 2; // PressureRef::Station
            }

            if (obs.tempC.has_value() || obs.windSpeedMs.has_value() ||
                obs.humidityPct.has_value() || obs.pressureHpa.has_value()) {
                out.push_back(std::move(obs));
                ++added;
            }
        }
        return added > 0;
    }
};

// ============================================================================
// 5. Colombia IDEAM (~370 official automatic stations via Socrata Open Data)
// ============================================================================
class ColombiaIdeamProvider final : public IStationProvider {
  public:
    std::string name() const override { return "Colombia-IDEAM"; }
    GeoBounds bounds() const override { return GeoBounds{-4.5, 13.6, -82.0, -66.5}; }
    ProviderTier providerTier() const override { return ProviderTier::RegionalLazy; }
    QualityTier qualityTier() const override { return QualityTier::OfficialNMHS; }
    VarMask supportedVars() const override { return VarMask::Temp | VarMask::Wind; }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        // Sensor codes: 0068 = Air temp 2m (°C), 0103 = Wind speed 10m (m/s),
        //               0104 = Wind direction 10m (deg)
        const std::string url =
            "https://www.datos.gov.co/resource/57sv-p2fu.json?"
            "$where=codigosensor%20in(%270068%27,%270103%27,%270104%27)"
            "&$order=fechaobservacion%20DESC&$limit=5000";
        const std::string cachePath =
            (fs::path(cacheDir) / "colombia_ideam" / "latest.json").string();
        std::string body;
        if (!http_utils::httpGetCached(url, cachePath, kLiveTtlSec, body, 25L)) {
            return false;
        }
        mini_json::JsonValue root;
        if (!mini_json::parseJson(body, root) || !root.isArray()) return false;

        std::unordered_map<std::string, StationObs> byStation;
        for (const auto &row : *root.asArray()) {
            if (!row.isObject()) continue;
            const auto *codeV = row.field("codigoestacion");
            const auto *sensV = row.field("codigosensor");
            const auto *valV = row.field("valorobservado");
            const auto *latV = row.field("latitud");
            const auto *lonV = row.field("longitud");
            if (!codeV || !sensV || !valV || !latV || !lonV) continue;

            const std::string code = codeV->asString();
            const std::string sensor = sensV->asString();
            const double val = valV->asDouble(NAN);
            const double lat = latV->asDouble(NAN);
            const double lon = lonV->asDouble(NAN);
            if (code.empty() || !std::isfinite(val) || !validLatLon(lat, lon)) continue;

            // Colombia local time is COT (UTC-5)
            int64_t ts = 0;
            if (const auto *tsV = row.field("fechaobservacion"); tsV && tsV->isString()) {
                ts = parseIso8601Utc(tsV->asString(), -5 * 3600);
            }
            if (ts <= 0) ts = nowUtcSec();

            auto &obs = byStation[code];
            if (obs.stationId.empty()) {
                obs.stationId = "IDEAM:" + code;
                obs.latDeg = lat;
                obs.lonDeg = lon;
                obs.timestampSec = ts;
                obs.qualityTier = QualityTier::OfficialNMHS;
            } else if (ts > obs.timestampSec) {
                obs.timestampSec = ts;
            }

            // Rows are ordered DESC by fechaobservacion: keep the first (newest) per sensor
            if (sensor == "0068" && !obs.tempC.has_value() && val >= -15.0 && val <= 55.0) {
                obs.tempC = val;
            } else if (sensor == "0103" && !obs.windSpeedMs.has_value() &&
                       val >= 0.0 && val <= 80.0) {
                obs.windSpeedMs = val;
            } else if (sensor == "0104" && !obs.windDirDeg.has_value() &&
                       val >= 0.0 && val <= 360.0) {
                obs.windDirDeg = val;
            }
        }

        size_t added = 0;
        for (auto &[_, obs] : byStation) {
            if (obs.tempC.has_value() || obs.windSpeedMs.has_value()) {
                out.push_back(std::move(obs));
                ++added;
            }
        }
        return added > 0;
    }
};

// ============================================================================
// 6. Australia BOM FTP (7 state XML feeds, ~805 official AWS stations)
// ============================================================================
class AustraliaBomProvider final : public IStationProvider {
  public:
    std::string name() const override { return "Australia-BOM-FTP"; }
    GeoBounds bounds() const override { return GeoBounds{-44.5, -9.5, 112.0, 159.5}; }
    ProviderTier providerTier() const override { return ProviderTier::RegionalLazy; }
    QualityTier qualityTier() const override { return QualityTier::OfficialNMHS; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::Wind | VarMask::Humidity | VarMask::Pressure;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        static const std::vector<char> kStateCodes = {'D', 'N', 'Q', 'S', 'T', 'V', 'W'};
        std::vector<std::vector<StationObs>> perState(kStateCodes.size());

        runBoundedParallel(kStateCodes.size(), 4, [&](size_t i) {
            const char code = kStateCodes[i];
            const std::string prod = std::string("ID") + code + "60920.xml";
            const std::string url = "ftp://ftp.bom.gov.au/anon/gen/fwo/" + prod;
            const std::string cachePath =
                (fs::path(cacheDir) / "bom_ftp" / prod).string();
            std::string body;
            if (!http_utils::httpGetCached(url, cachePath, kLiveTtlSec, body, 35L)) {
                return;
            }
            parseBomXml(body, perState[i]);
        });

        size_t added = 0;
        for (auto &vec : perState) {
            for (auto &obs : vec) {
                out.push_back(std::move(obs));
                ++added;
            }
        }
        return added > 0;
    }

  private:
    static std::string extractAttr(const std::string &tag, const std::string &attr) {
        const std::string key = attr + "=\"";
        size_t pos = tag.find(key);
        if (pos == std::string::npos) return {};
        pos += key.size();
        const size_t end = tag.find('"', pos);
        if (end == std::string::npos) return {};
        return tag.substr(pos, end - pos);
    }

    static void parseBomXml(const std::string &xml, std::vector<StationObs> &dst) {
        size_t pos = 0;
        while (true) {
            const size_t stnStart = xml.find("<station ", pos);
            if (stnStart == std::string::npos) break;
            const size_t stnTagEnd = xml.find('>', stnStart);
            if (stnTagEnd == std::string::npos) break;
            const size_t stnClose = xml.find("</station>", stnTagEnd);
            if (stnClose == std::string::npos) break;
            pos = stnClose + 10;

            const std::string stnTag = xml.substr(stnStart, stnTagEnd - stnStart + 1);
            const std::string stnBlock = xml.substr(stnTagEnd + 1, stnClose - stnTagEnd - 1);

            double lat = NAN, lon = NAN;
            if (!parseDoubleStrict(extractAttr(stnTag, "lat"), lat) ||
                !parseDoubleStrict(extractAttr(stnTag, "lon"), lon) ||
                !validLatLon(lat, lon)) {
                continue;
            }

            std::string sid = extractAttr(stnTag, "bom-id");
            if (sid.empty()) sid = extractAttr(stnTag, "wmo-id");
            if (sid.empty()) continue;

            StationObs obs;
            obs.stationId = "BOM:" + sid;
            obs.latDeg = lat;
            obs.lonDeg = lon;
            obs.qualityTier = QualityTier::OfficialNMHS;

            double elev = 0.0;
            if (parseDoubleStrict(extractAttr(stnTag, "stn-height"), elev)) {
                obs.elevationM = elev;
                obs.hasElevation = true;
            }

            // Use the first <period ...> block (index="0", most recent observation)
            const size_t perStart = stnBlock.find("<period ");
            const size_t perTagEnd =
                (perStart != std::string::npos) ? stnBlock.find('>', perStart) : std::string::npos;
            const size_t perClose =
                (perTagEnd != std::string::npos) ? stnBlock.find("</period>", perTagEnd) : std::string::npos;
            if (perStart == std::string::npos || perTagEnd == std::string::npos ||
                perClose == std::string::npos) {
                continue;
            }

            const std::string perTag = stnBlock.substr(perStart, perTagEnd - perStart + 1);
            obs.timestampSec = parseIso8601Utc(extractAttr(perTag, "time-utc"), 0);
            if (obs.timestampSec <= 0) obs.timestampSec = nowUtcSec();

            const std::string perBody =
                stnBlock.substr(perTagEnd + 1, perClose - perTagEnd - 1);

            size_t ePos = 0;
            while (true) {
                const size_t eStart = perBody.find("<element ", ePos);
                if (eStart == std::string::npos) break;
                const size_t eTagEnd = perBody.find('>', eStart);
                if (eTagEnd == std::string::npos) break;
                const size_t eClose = perBody.find("</element>", eTagEnd);
                if (eClose == std::string::npos) break;
                ePos = eClose + 10;

                const std::string eTag = perBody.substr(eStart, eTagEnd - eStart + 1);
                const std::string eType = extractAttr(eTag, "type");
                const std::string eValStr = perBody.substr(eTagEnd + 1, eClose - eTagEnd - 1);

                double v = NAN;
                if (!parseDoubleStrict(eValStr, v)) continue;

                if (eType == "air_temperature" && v >= -30.0 && v <= 60.0) {
                    obs.tempC = v;
                } else if (eType == "wind_spd" && v >= 0.0 && v <= 220.0) {
                    obs.windSpeedMs = v * kKnotsToMs;
                } else if (eType == "wind_spd_kmh" && !obs.windSpeedMs.has_value() &&
                           v >= 0.0 && v <= 350.0) {
                    obs.windSpeedMs = v / 3.6;
                } else if (eType == "wind_dir_deg" && v >= 0.0 && v <= 360.0) {
                    obs.windDirDeg = v;
                } else if (eType == "rel-humidity" && v >= 0.0 && v <= 100.0) {
                    obs.humidityPct = v;
                } else if (eType == "msl_pres" &&
                           !obs.pressureHpa.has_value() && v >= 850.0 && v <= 1080.0) {
                    obs.pressureHpa = v;
                    obs.pressureRef = 1; // PressureRef::Mslp
                } else if (eType == "pres" &&
                           !obs.pressureHpa.has_value() && v >= 600.0 && v <= 1080.0) {
                    obs.pressureHpa = v;
                    obs.pressureRef = 2; // PressureRef::Station
                }
            }

            if (obs.tempC.has_value() || obs.windSpeedMs.has_value() ||
                obs.humidityPct.has_value() || obs.pressureHpa.has_value()) {
                dst.push_back(std::move(obs));
            }
        }
    }
};

// ============================================================================
// 7. Hong Kong HKO (39 AWS Temp + 29 Wind + 2 Solar GHI)
// ============================================================================
class HongKongHkoProvider final : public IStationProvider {
  public:
    std::string name() const override { return "HongKong-HKO"; }
    GeoBounds bounds() const override { return GeoBounds{22.1, 22.6, 113.8, 114.5}; }
    ProviderTier providerTier() const override { return ProviderTier::RegionalLazy; }
    QualityTier qualityTier() const override { return QualityTier::OfficialNMHS; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::SolarGhi | VarMask::Wind;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        struct Coord {
            double lat;
            double lon;
            double elevM;
        };
        static const std::unordered_map<std::string, Coord> kCoords = {
            {"Central Pier", {22.2889, 114.1558, 10.0}},
            {"Chek Lap Kok", {22.3094, 113.9219, 14.0}},
            {"Cheung Chau", {22.2011, 114.0267, 72.0}},
            {"Cheung Chau Beach", {22.2108, 114.0292, 12.0}},
            {"Clear Water Bay", {22.2856, 114.2892, 115.0}},
            {"Green Island", {22.2850, 114.1128, 90.0}},
            {"Happy Valley", {22.2706, 114.1836, 15.0}},
            {"HK Observatory", {22.3019, 114.1742, 32.0}},
            {"HK Park", {22.2783, 114.1622, 41.0}},
            {"Kai Tak", {22.3097, 114.2133, 4.0}},
            {"Kai Tak Runway Park", {22.3097, 114.2133, 4.0}},
            {"Kau Sai Chau", {22.3703, 114.3125, 39.0}},
            {"King's Park", {22.3119, 114.1728, 65.0}},
            {"Kowloon City", {22.3350, 114.1847, 18.0}},
            {"Kwun Tong", {22.3186, 114.2247, 75.0}},
            {"Lamma Island", {22.2261, 114.1086, 40.0}},
            {"Lau Fau Shan", {22.4689, 113.9836, 31.0}},
            {"Ngong Ping", {22.2586, 113.9128, 593.0}},
            {"North Point", {22.2944, 114.1997, 15.0}},
            {"Pak Tam Chung", {22.3811, 114.3231, 12.0}},
            {"Peng Chau", {22.2911, 114.0433, 30.0}},
            {"Sai Kung", {22.3756, 114.2744, 4.0}},
            {"Sha Chau", {22.3458, 113.8911, 21.0}},
            {"Sha Tin", {22.4025, 114.2100, 6.0}},
            {"Sham Shui Po", {22.3358, 114.1369, 25.0}},
            {"Shau Kei Wan", {22.2817, 114.2361, 50.0}},
            {"Shek Kong", {22.4361, 114.0847, 16.0}},
            {"Sheung Shui", {22.5019, 114.1111, 14.0}},
            {"Stanley", {22.2142, 114.2186, 25.0}},
            {"Star Ferry", {22.2933, 114.1686, 12.0}},
            {"Ta Kwu Ling", {22.5286, 114.1567, 15.0}},
            {"Tai Lung", {22.5011, 114.1228, 18.0}},
            {"Tai Mei Tuk", {22.4753, 114.2375, 12.0}},
            {"Tai Mo Shan", {22.4106, 114.1244, 955.0}},
            {"Tai Po", {22.4461, 114.1789, 15.0}},
            {"Tai Po Kau", {22.4425, 114.1842, 10.0}},
            {"Tap Mun", {22.4714, 114.3606, 26.0}},
            {"Tate's Cairn", {22.3578, 114.2178, 575.0}},
            {"The Peak", {22.2642, 114.1550, 406.0}},
            {"Tseung Kwan O", {22.3158, 114.2556, 38.0}},
            {"Tsing Yi", {22.3442, 114.1100, 22.0}},
            {"Tsuen Wan Ho Koon", {22.3836, 114.1078, 142.0}},
            {"Tsuen Wan Shing Mun Valley", {22.3756, 114.1267, 35.0}},
            {"Tuen Mun", {22.3858, 113.9642, 63.0}},
            {"Waglan Island", {22.1822, 114.3033, 56.0}},
            {"Wetland Park", {22.4667, 114.0089, 8.0}},
            {"Wong Chuk Hang", {22.2478, 114.1736, 30.0}},
            {"Wong Tai Sin", {22.3394, 114.2053, 21.0}},
            {"Yuen Long Park", {22.4408, 114.0183, 35.0}},
        };

        auto parseHkoTime = [](const std::string &tsStr) -> int64_t {
            if (tsStr.size() < 12) return nowUtcSec();
            int Y = 0, M = 0, D = 0, h = 0, m = 0;
            if (std::sscanf(tsStr.c_str(), "%4d%2d%2d%2d%2d", &Y, &M, &D, &h, &m) < 5) {
                return nowUtcSec();
            }
            std::tm tm{};
            tm.tm_year = Y - 1900;
            tm.tm_mon = M - 1;
            tm.tm_mday = D;
            tm.tm_hour = h;
            tm.tm_min = m;
            return timegmUtc(tm) - 8 * 3600; // HKT = UTC+8
        };

        std::string tempCsv, windCsv, solarCsv;
        http_utils::httpGetCached(
            "https://data.weather.gov.hk/weatherAPI/hko_data/regional-weather/latest_1min_temperature.csv",
            (fs::path(cacheDir) / "hko" / "temp.csv").string(),
            kLiveTtlSec, tempCsv, 15L);
        http_utils::httpGetCached(
            "https://data.weather.gov.hk/weatherAPI/hko_data/regional-weather/latest_10min_wind.csv",
            (fs::path(cacheDir) / "hko" / "wind.csv").string(),
            kLiveTtlSec, windCsv, 15L);
        http_utils::httpGetCached(
            "https://data.weather.gov.hk/weatherAPI/hko_data/regional-weather/latest_1min_solar.csv",
            (fs::path(cacheDir) / "hko" / "solar.csv").string(),
            kLiveTtlSec, solarCsv, 15L);

        std::unordered_map<std::string, StationObs> byName;
        auto getOrCreate = [&](const std::string &stnName, int64_t ts) -> StationObs * {
            const auto cit = kCoords.find(stnName);
            if (cit == kCoords.end()) return nullptr;
            auto &obs = byName[stnName];
            if (obs.stationId.empty()) {
                obs.stationId = "HKO:" + stnName;
                obs.latDeg = cit->second.lat;
                obs.lonDeg = cit->second.lon;
                obs.elevationM = cit->second.elevM;
                obs.hasElevation = true;
                obs.timestampSec = ts;
                obs.qualityTier = QualityTier::OfficialNMHS;
            }
            return &obs;
        };

        // Parse temperature CSV
        if (!tempCsv.empty()) {
            std::istringstream iss(tempCsv);
            std::string line;
            std::getline(iss, line); // header
            while (std::getline(iss, line)) {
                auto cols = splitCsvLine(line);
                if (cols.size() < 3) continue;
                double t = NAN;
                if (!parseDoubleStrict(cols[2], t) || t < -10.0 || t > 50.0) continue;
                if (auto *obs = getOrCreate(trimStr(cols[1]), parseHkoTime(cols[0]))) {
                    obs->tempC = t;
                }
            }
        }

        // Parse wind CSV
        if (!windCsv.empty()) {
            std::istringstream iss(windCsv);
            std::string line;
            std::getline(iss, line); // header
            while (std::getline(iss, line)) {
                auto cols = splitCsvLine(line);
                if (cols.size() < 4) continue;
                double kmh = NAN;
                if (!parseDoubleStrict(cols[3], kmh) || kmh < 0.0 || kmh > 300.0) continue;
                if (auto *obs = getOrCreate(trimStr(cols[1]), parseHkoTime(cols[0]))) {
                    obs->windSpeedMs = kmh / 3.6;
                    if (auto deg = compassToDeg(cols[2])) obs->windDirDeg = *deg;
                }
            }
        }

        // Parse solar CSV (Global Solar Radiation in W/m^2)
        if (!solarCsv.empty()) {
            std::istringstream iss(solarCsv);
            std::string line;
            std::getline(iss, line); // header
            while (std::getline(iss, line)) {
                auto cols = splitCsvLine(line);
                if (cols.size() < 3) continue;
                double ghi = NAN;
                if (!parseDoubleStrict(cols[2], ghi)) continue;
                const int64_t ts = parseHkoTime(cols[0]);
                double wm2 = 0.0;
                int64_t midTs = ts;
                if (normalizeSolarWm2(ghi, SolarUnit::Wm2, 60, ts, wm2, midTs)) {
                    if (auto *obs = getOrCreate(trimStr(cols[1]), ts)) {
                        obs->solarWm2 = wm2;
                        obs->solarTimestampSec = midTs;
                    }
                }
            }
        }

        size_t added = 0;
        for (auto &[_, obs] : byName) {
            if (obs.tempC.has_value() || obs.windSpeedMs.has_value() ||
                obs.solarWm2.has_value()) {
                out.push_back(std::move(obs));
                ++added;
            }
        }
        return added > 0;
    }
};

// ============================================================================
// 8. Singapore NEA Real-Time API (Temp + Wind Speed + Wind Dir)
// ============================================================================
class SingaporeNeaProvider final : public IStationProvider {
  public:
    std::string name() const override { return "Singapore-NEA"; }
    GeoBounds bounds() const override { return GeoBounds{1.15, 1.50, 103.55, 104.10}; }
    ProviderTier providerTier() const override { return ProviderTier::RegionalLazy; }
    QualityTier qualityTier() const override { return QualityTier::OfficialNMHS; }
    VarMask supportedVars() const override { return VarMask::Temp | VarMask::Wind; }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        std::unordered_map<std::string, StationObs> byId;

        auto ingest = [&](const std::string &endpoint, const std::string &cacheName,
                          int kind) {
            std::string body;
            const std::string url =
                "https://api-open.data.gov.sg/v2/real-time/api/" + endpoint;
            const std::string cachePath =
                (fs::path(cacheDir) / "singapore_nea" / cacheName).string();
            if (!http_utils::httpGetCached(url, cachePath, kLiveTtlSec, body, 15L)) {
                return;
            }
            mini_json::JsonValue root;
            if (!mini_json::parseJson(body, root)) return;
            const auto *data = root.field("data");
            if (!data || !data->isObject()) return;

            if (const auto *stns = data->field("stations"); stns && stns->isArray()) {
                for (const auto &s : *stns->asArray()) {
                    const auto *idV = s.field("id");
                    const auto *loc = s.field("location");
                    if (!idV || !idV->isString() || !loc || !loc->isObject()) continue;
                    const auto *latV = loc->field("latitude");
                    const auto *lonV = loc->field("longitude");
                    if (!latV || !lonV) continue;
                    const double lat = latV->asDouble(NAN);
                    const double lon = lonV->asDouble(NAN);
                    if (!validLatLon(lat, lon)) continue;

                    const std::string id = idV->asString();
                    auto &obs = byId[id];
                    if (obs.stationId.empty()) {
                        obs.stationId = "SG-NEA:" + id;
                        obs.latDeg = lat;
                        obs.lonDeg = lon;
                        obs.qualityTier = QualityTier::OfficialNMHS;
                    }
                }
            }

            const auto *readings = data->field("readings");
            if (!readings || !readings->isArray() || readings->asArray()->empty()) return;
            const auto &latest = (*readings->asArray())[0];
            int64_t ts = 0;
            if (const auto *tsV = latest.field("timestamp"); tsV && tsV->isString()) {
                ts = parseIso8601Utc(tsV->asString(), 8 * 3600);
            }
            if (ts <= 0) ts = nowUtcSec();

            const auto *arr = latest.field("data");
            if (!arr || !arr->isArray()) return;
            for (const auto &r : *arr->asArray()) {
                const auto *idV = r.field("stationId");
                const auto *vV = r.field("value");
                if (!idV || !idV->isString() || !vV || vV->isNull()) continue;
                const auto it = byId.find(idV->asString());
                if (it == byId.end()) continue;
                const double v = vV->asDouble(NAN);
                if (!std::isfinite(v)) continue;

                it->second.timestampSec = ts;
                if (kind == 0 && v >= 10.0 && v <= 48.0) {
                    it->second.tempC = v;
                } else if (kind == 1 && v >= 0.0 && v <= 150.0) {
                    // NEA wind-speed readingUnit is knots
                    it->second.windSpeedMs = v * kKnotsToMs;
                } else if (kind == 2 && v >= 0.0 && v <= 360.0) {
                    it->second.windDirDeg = v;
                }
            }
        };

        ingest("air-temperature", "temp.json", 0);
        ingest("wind-speed", "wind_spd.json", 1);
        ingest("wind-direction", "wind_dir.json", 2);

        size_t added = 0;
        for (auto &[_, obs] : byId) {
            if (obs.tempC.has_value() || obs.windSpeedMs.has_value()) {
                out.push_back(std::move(obs));
                ++added;
            }
        }
        return added > 0;
    }
};

} // namespace

void registerExtraGlobalProviders(StationProviderPool &pool) {
    // 1. NOAA GML SURFRAD + SOLRAD (BSRN-grade 1-min solar/meteo backbone, 15 sites)
    pool.addProvider(std::make_shared<NoaaGmlRadiationProvider>());

    // 2. US IEM Regional DOT RWIS clusters (30 active states + ISUSM solar, ~2,437 stations)
    const VarMask kTw = VarMask::Temp | VarMask::Wind | VarMask::Humidity | VarMask::Pressure;
    const VarMask kTws = kTw | VarMask::SolarGhi;

    pool.addProvider(std::make_shared<IemNetworkClusterProvider>(
        "IEM-RWIS-PacificNW", GeoBounds{41.5, 49.5, -125.0, -110.5},
        std::vector<std::string>{"WA_RWIS", "OR_RWIS", "ID_RWIS"}, kTw));

    pool.addProvider(std::make_shared<IemNetworkClusterProvider>(
        "IEM-RWIS-Southwest", GeoBounds{31.0, 42.5, -124.8, -102.5},
        std::vector<std::string>{"CA_RWIS", "NV_RWIS", "AZ_RWIS", "UT_RWIS", "NM_RWIS"}, kTw));

    pool.addProvider(std::make_shared<IemNetworkClusterProvider>(
        "IEM-RWIS-Rockies", GeoBounds{36.8, 49.5, -116.5, -101.5},
        std::vector<std::string>{"MT_RWIS", "WY_RWIS", "CO_RWIS"}, kTw));

    pool.addProvider(std::make_shared<IemNetworkClusterProvider>(
        "IEM-RWIS-UpperMidwest", GeoBounds{40.0, 49.5, -104.5, -86.5},
        std::vector<std::string>{"SD_RWIS", "NE_RWIS", "MN_RWIS", "IA_RWIS", "WI_RWIS", "ISUSM"},
        kTws));

    pool.addProvider(std::make_shared<IemNetworkClusterProvider>(
        "IEM-RWIS-GreatLakes", GeoBounds{37.5, 48.5, -91.5, -80.0},
        std::vector<std::string>{"IL_RWIS", "IN_RWIS", "MI_RWIS", "OH_RWIS"}, kTw));

    pool.addProvider(std::make_shared<IemNetworkClusterProvider>(
        "IEM-RWIS-Northeast", GeoBounds{37.8, 47.6, -80.8, -66.8},
        std::vector<std::string>{"PA_RWIS", "NY_RWIS", "MD_RWIS", "CT_RWIS",
                                 "MA_RWIS", "VT_RWIS", "NH_RWIS", "ME_RWIS"},
        kTw));

    pool.addProvider(std::make_shared<IemNetworkClusterProvider>(
        "IEM-RWIS-Southeast", GeoBounds{30.0, 35.5, -86.0, -78.0},
        std::vector<std::string>{"GA_RWIS", "SC_RWIS"}, kTw));

    pool.addProvider(std::make_shared<IemNetworkClusterProvider>(
        "IEM-RWIS-Alaska", GeoBounds{51.0, 71.5, -170.0, -130.0},
        std::vector<std::string>{"AK_RWIS"}, kTw));

    pool.addProvider(std::make_shared<IemNetworkClusterProvider>(
        "IEM-MX-ASOS", GeoBounds{14.5, 33.0, -118.0, -86.5},
        std::vector<std::string>{"MX__ASOS"}, kTw, QualityTier::OfficialAviation));

    // 3. Texas TexMesonet (131 official stations with Temp, Solar GHI, Wind)
    pool.addProvider(std::make_shared<TexMesonetProvider>());

    // 4. Japan JMA AMeDAS (~916 active stations with Temp + Wind)
    pool.addProvider(std::make_shared<JmaAmedasProvider>());

    // 5. Colombia IDEAM (~370 active stations with Temp + Wind)
    pool.addProvider(std::make_shared<ColombiaIdeamProvider>());

    // 6. Australia BOM FTP (7 state XML feeds, ~805 stations with Temp + Wind)
    pool.addProvider(std::make_shared<AustraliaBomProvider>());

    // 7. Hong Kong HKO (~44 stations with Temp + Wind + Solar GHI)
    pool.addProvider(std::make_shared<HongKongHkoProvider>());

    // 8. Singapore NEA (~18 stations with Temp + Wind)
    pool.addProvider(std::make_shared<SingaporeNeaProvider>());
}
