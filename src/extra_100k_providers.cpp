#include "extra_100k_providers.hpp"

#include "http_utils.hpp"
#include "mini_json.hpp"
#include "netcdf3_reader.hpp"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <filesystem>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

namespace fs = std::filesystem;

namespace {

constexpr int kLiveTtlSec = 15 * 60;
constexpr double kKelvinOffset = 273.15;
constexpr double kKnotsToMs = 0.514444;
constexpr double kFillThreshold = 1e30;

int64_t timegmUtc(std::tm &tmUtc) {
#if defined(_WIN32)
    return static_cast<int64_t>(_mkgmtime(&tmUtc));
#else
    return static_cast<int64_t>(timegm(&tmUtc));
#endif
}

int64_t nowUtcSec() { return static_cast<int64_t>(std::time(nullptr)); }

std::string trimStr(const std::string &s) {
    size_t a = 0;
    while (a < s.size() && std::isspace(static_cast<unsigned char>(s[a]))) {
        ++a;
    }
    size_t b = s.size();
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) {
        --b;
    }
    return s.substr(a, b - a);
}

bool validLatLon(double lat, double lon) {
    if (!std::isfinite(lat) || !std::isfinite(lon)) return false;
    if (lat < -90.0 || lat > 90.0 || lon < -180.0 || lon > 180.0) return false;
    if (std::abs(lat) < 1e-6 && std::abs(lon) < 1e-6) return false;
    return true;
}

int64_t parseIso8601Utc(const std::string &iso) {
    if (iso.size() < 16) return 0;
    int Y = 0, M = 0, D = 0, h = 0, m = 0, s = 0;
    int matched = std::sscanf(iso.c_str(), "%d-%d-%d%*c%d:%d:%d", &Y, &M, &D,
                              &h, &m, &s);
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

    for (size_t i = 16; i < iso.size(); ++i) {
        const char c = iso[i];
        if (c == 'Z' || c == 'z') break;
        if (c == '+' || c == '-') {
            int tzh = 0, tzm = 0;
            if (std::sscanf(iso.c_str() + i + 1, "%d:%d", &tzh, &tzm) >= 1) {
                const int tzOffsetSec =
                    (c == '+' ? 1 : -1) * (tzh * 3600 + tzm * 60);
                utc -= tzOffsetSec;
            }
            break;
        }
    }
    return utc;
}

std::string urlEncode(const std::string &s) {
    static constexpr char kHex[] = "0123456789ABCDEF";
    std::string out;
    out.reserve(s.size() * 3 / 2);
    for (unsigned char c : s) {
        if (std::isalnum(c) || c == '-' || c == '_' || c == '.' || c == '~') {
            out.push_back(static_cast<char>(c));
        } else {
            out.push_back('%');
            out.push_back(kHex[(c >> 4) & 0x0F]);
            out.push_back(kHex[c & 0x0F]);
        }
    }
    return out;
}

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
                const size_t idx =
                    nextIdx.fetch_add(1, std::memory_order_relaxed);
                if (idx >= count) break;
                fn(idx);
            }
        });
    }
    for (auto &w : workers) w.join();
}

// ============================================================================
// 1. ItaliaMeteo MeteoHub (Official Regional ARPA/DPCN/SIR + MeteoNetwork MNW)
//    Endpoint: https://meteohub.agenziaitaliameteo.it/api/observations
//    Zero-auth, CCBY_COMPLIANT license group.
//    Covers 17 of 20 Italian regions' official regional networks + nationwide
//    MeteoNetwork (mnw) (~3,300+ Temp, ~1,680+ Wind, ~400+ Solar).
//    Note: official dpcn-abruzzo, dpcn-sardegna, and dpcn-valledaosta feeds
//    are absent from MeteoHub's CCBY_COMPLIANT catalog.
// ============================================================================
class ItaliaMeteoHubProvider final : public IStationProvider {
  public:
    std::string name() const override { return "ItaliaMeteo-MeteoHub"; }
    GeoBounds bounds() const override { return GeoBounds{35.3, 47.2, 6.5, 18.8}; }
    bool isGlobal() const override { return false; }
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

    bool fetchHistory(const std::vector<std::string> &, WeatherVar, int64_t,
                      int64_t, const std::string &, std::vector<DataPoint> &,
                      std::function<void(float)>) override {
        return false;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        std::error_code ec;
        fs::create_directories(fs::path(cacheDir) / "meteohub_it", ec);

        // Build 2-hour UTC reftime window rounded to current UTC hour
        const int64_t nowSec = nowUtcSec();
        const int64_t startSec = nowSec - 2 * 3600;
        auto fmtDateHour = [](int64_t sec, const char *mm) -> std::string {
            std::time_t tt = static_cast<std::time_t>(sec);
            std::tm tmUtc{};
#if defined(_WIN32)
            gmtime_s(&tmUtc, &tt);
#else
            gmtime_r(&tt, &tmUtc);
#endif
            char buf[32];
            std::snprintf(buf, sizeof(buf), "%04d-%02d-%02d %02d:%s",
                          tmUtc.tm_year + 1900, tmUtc.tm_mon + 1, tmUtc.tm_mday,
                          tmUtc.tm_hour, mm);
            return std::string(buf);
        };

        const std::string reftime = "reftime: >=" + fmtDateHour(startSec, "00") +
                                    ",<=" + fmtDateHour(nowSec, "59");

        struct ProdSpec {
            const char *bcode;
            const char *cacheFile;
        };
        static const std::vector<ProdSpec> kProds = {
            {"B12101", "temp_B12101.json"},    // Air temp (K -> C)
            {"B11002", "wind_B11002.json"},    // Wind speed (m/s)
            {"B11001", "wdir_B11001.json"},    // Wind dir (deg)
            {"B14198", "solar_B14198.json"},   // Global irradiance (W/m^2)
            {"B13003", "rh_B13003.json"},      // Relative humidity (%)
            {"B10004", "press_B10004.json"},   // Pressure (Pa -> hPa)
        };

        std::vector<std::string> bodies(kProds.size());
        runBoundedParallel(kProds.size(), 3, [&](size_t i) {
            const std::string q = reftime + ";product:" + kProds[i].bcode +
                                  ";license:CCBY_COMPLIANT";
            const std::string url =
                "https://meteohub.agenziaitaliameteo.it/api/observations?q=" +
                urlEncode(q) + "&last=true&reliabilityCheck=true";
            const std::string cachePath =
                (fs::path(cacheDir) / "meteohub_it" / kProds[i].cacheFile)
                    .string();
            http_utils::httpGetCached(url, cachePath, kLiveTtlSec, bodies[i],
                                      30L);
        });

        std::unordered_map<std::string, StationObs> byKey;
        byKey.reserve(4096);

        for (size_t i = 0; i < kProds.size(); ++i) {
            if (bodies[i].empty()) continue;
            mini_json::JsonValue root;
            if (!mini_json::parseJson(bodies[i], root)) continue;
            const auto *dataVal = root.field("data");
            if (!dataVal || !dataVal->isArray()) continue;

            const std::string bcode = kProds[i].bcode;
            for (const auto &item : *dataVal->asArray()) {
                if (!item.isObject()) continue;
                const auto *stat = item.field("stat");
                const auto *prods = item.field("prod");
                if (!stat || !stat->isObject() || !prods || !prods->isArray()) {
                    continue;
                }
                const auto *latV = stat->field("lat");
                const auto *lonV = stat->field("lon");
                if (!latV || !lonV || latV->isNull() || lonV->isNull()) {
                    continue;
                }
                const double lat = latV->asDouble(NAN);
                const double lon = lonV->asDouble(NAN);
                if (!validLatLon(lat, lon)) continue;

                std::string net = "it";
                if (const auto *netV = stat->field("net");
                    netV && netV->isString() && !netV->asString().empty()) {
                    net = netV->asString();
                }

                // Extract latest reliable value across prod[] entries
                double bestVal = NAN;
                int64_t bestTs = 0;
                for (const auto &p : *prods->asArray()) {
                    if (!p.isObject()) continue;
                    const auto *vals = p.field("val");
                    if (!vals || !vals->isArray()) continue;
                    const auto &vArr = *vals->asArray();
                    for (size_t k = vArr.size(); k-- > 0;) {
                        const auto &entry = vArr[k];
                        if (!entry.isObject()) continue;
                        if (const auto *relV = entry.field("rel");
                            relV && !relV->isNull() && relV->asInt64(1) == 0) {
                            continue;
                        }
                        const auto *valV = entry.field("val");
                        if (!valV || valV->isNull()) continue;
                        const double v = valV->asDouble(NAN);
                        if (!std::isfinite(v)) continue;
                        int64_t ts = 0;
                        if (const auto *refV = entry.field("ref");
                            refV && refV->isString()) {
                            ts = parseIso8601Utc(refV->asString());
                        }
                        if (ts <= 0) ts = nowSec;
                        if (!std::isfinite(bestVal) || ts > bestTs) {
                            bestVal = v;
                            bestTs = ts;
                        }
                        break;
                    }
                }
                if (!std::isfinite(bestVal)) continue;

                // Key by network + quantized lat/lon (1e-5 deg ~ 1m)
                char keyBuf[96];
                std::snprintf(keyBuf, sizeof(keyBuf), "%s:%.5f,%.5f",
                              net.c_str(), lat, lon);
                std::string key(keyBuf);

                auto &obs = byKey[key];
                if (obs.stationId.empty()) {
                    obs.stationId = "METEOHUB:" + key;
                    obs.latDeg = lat;
                    obs.lonDeg = lon;
                    obs.timestampSec = bestTs;
                    obs.qualityTier = (net == "mnw")
                                          ? QualityTier::CitizenIoT
                                          : QualityTier::OfficialNMHS;
                } else if (bestTs > obs.timestampSec) {
                    obs.timestampSec = bestTs;
                }

                if (bcode == "B12101") {
                    const double tc = bestVal - kKelvinOffset;
                    if (tc >= -50.0 && tc <= 55.0) {
                        obs.tempC = tc;
                        obs.tempTimestampSec = bestTs;
                    }
                } else if (bcode == "B11002") {
                    if (bestVal >= 0.0 && bestVal <= 100.0) {
                        obs.windSpeedMs = bestVal;
                        obs.windTimestampSec = bestTs;
                    }
                } else if (bcode == "B11001") {
                    if (bestVal >= 0.0 && bestVal <= 360.0) {
                        obs.windDirDeg = bestVal;
                    }
                } else if (bcode == "B14198") {
                    double wm2 = 0.0;
                    int64_t midTs = bestTs;
                    if (normalizeSolarWm2(bestVal, SolarUnit::Wm2, 0, bestTs,
                                          wm2, midTs)) {
                        obs.solarWm2 = wm2;
                        obs.solarTimestampSec = midTs;
                    }
                } else if (bcode == "B13003") {
                    if (bestVal >= 0.0 && bestVal <= 100.0) {
                        obs.humidityPct = bestVal;
                    }
                } else if (bcode == "B10004") {
                    const double hpa = bestVal * 0.01;
                    if (hpa >= 450.0 && hpa <= 1090.0) {
                        obs.pressureHpa = hpa;
                        // MeteoHub /api/observations stat lacks station altitude;
                        // leave pressureRef = 0 (Unknown) unless elevation is known
                        // so getVarValue does not reject sea-level/unknown-elev stations.
                        obs.pressureRef = obs.hasKnownElevation() ? 2 : 0;
                    }
                }
            }
        }

        out.reserve(byKey.size());
        for (auto &[_, obs] : byKey) {
            if (obs.tempC.has_value() || obs.windSpeedMs.has_value() ||
                obs.solarWm2.has_value() || obs.humidityPct.has_value() ||
                obs.pressureHpa.has_value()) {
                out.push_back(std::move(obs));
            }
        }
        return !out.empty();
    }
};

// ============================================================================
// 2. Additional NOAA MADIS Public1 NetCDF-3 Surface Feeds
//    (LDAD/rwis, LDAD/hfmetar, LDAD/nepp — not in src/madis_provider.cpp)
// ============================================================================
bool isValidNc3Scalar(double v, const Nc3Var *var) {
    if (!std::isfinite(v)) return false;
    if (std::fabs(v) > kFillThreshold) return false;
    if (var && var->fillValue.has_value()) {
        const double fv = *var->fillValue;
        const double tol = 1e-3 * std::max(1.0, std::fabs(fv));
        if (std::fabs(v - fv) <= tol) return false;
    }
    return true;
}

bool passesNc3DdQc(const Netcdf3Reader &nc, const Nc3Var *ddVar,
                   size_t recIdx) {
    if (!ddVar) return true;
    const auto flag = nc.readRecordByte(*ddVar, recIdx);
    if (!flag.has_value()) return true;
    return *flag != 'X' && *flag != 'B';
}

std::vector<std::string> parseMadisDirFiles(const std::string &html) {
    std::vector<std::string> files;
    size_t pos = 0;
    while ((pos = html.find("href=\"", pos)) != std::string::npos) {
        pos += 6;
        const size_t end = html.find('"', pos);
        if (end == std::string::npos) break;
        const size_t len = end - pos;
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
            if (digitsOk) files.emplace_back(html, pos, len);
        }
        pos = end + 1;
    }
    std::sort(files.begin(), files.end());
    files.erase(std::unique(files.begin(), files.end()), files.end());
    return files;
}

int64_t parseMadisFileUtc(const std::string &fname) {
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
    return timegmUtc(tm);
}

struct ExtraMadisConfig {
    std::string displayName;
    std::string cacheKey;
    std::string baseUrl;
    GeoBounds bounds;
    VarMask vars;
    QualityTier qualityTier;
    long timeoutSec{30L};
};

class ExtraMadisProvider final : public IStationProvider {
  public:
    explicit ExtraMadisProvider(ExtraMadisConfig cfg) : cfg_(std::move(cfg)) {}

    std::string name() const override { return cfg_.displayName; }
    GeoBounds bounds() const override { return cfg_.bounds; }
    bool isGlobal() const override { return false; }
    VarMask supportedVars() const override { return cfg_.vars; }
    ProviderTier providerTier() const override {
        return ProviderTier::RegionalLazy;
    }
    QualityTier qualityTier() const override { return cfg_.qualityTier; }
    FetchMode fetchMode() const override { return FetchMode::BulkSnapshot; }

    bool fetchHistory(const std::vector<std::string> &, WeatherVar, int64_t,
                      int64_t, const std::string &, std::vector<DataPoint> &,
                      std::function<void(float)>) override {
        return false;
    }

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

        const auto files = parseMadisDirFiles(idxHtml);
        if (files.empty()) return false;
        std::string latestFile = files.back();
        if (files.size() >= 2) {
            const int64_t newestUtc = parseMadisFileUtc(files.back());
            if (newestUtc > 0 && (nowUtcSec() - newestUtc) < 3000) {
                latestFile = files[files.size() - 2];
            }
        }

        const std::string gzPath =
            cacheDir + "/" + cfg_.cacheKey + "_" + latestFile;
        std::string gzBytes;
        if (!http_utils::httpGetCached(cfg_.baseUrl + latestFile, gzPath,
                                       kLiveTtlSec, gzBytes, cfg_.timeoutSec)) {
            return false;
        }

        Netcdf3Reader nc;
        if (!nc.openBuffer(gzBytes)) return false;
        const uint32_t nRecs = nc.numRecords();
        if (nRecs == 0) return false;

        const Nc3Var *vStaId = nc.findVariable("stationId");
        if (!vStaId) vStaId = nc.findVariable("stationName");
        const Nc3Var *vLat = nc.findVariable("latitude");
        const Nc3Var *vLon = nc.findVariable("longitude");
        const Nc3Var *vElev = nc.findVariable("elevation");
        const Nc3Var *vTime = nc.findVariable("observationTime");
        if (!vTime) vTime = nc.findVariable("timeObs");
        if (!vStaId || !vLat || !vLon) return false;

        const Nc3Var *vTemp = nc.findVariable("temperature");
        const Nc3Var *vTempDD = nc.findVariable("temperatureDD");
        const Nc3Var *vWind = nc.findVariable("windSpeed");
        const Nc3Var *vWindDD = nc.findVariable("windSpeedDD");
        const Nc3Var *vWindDir = nc.findVariable("windDir");
        const Nc3Var *vWindDirDD = nc.findVariable("windDirDD");
        const Nc3Var *vRh = nc.findVariable("relHumidity");
        const Nc3Var *vRhDD = nc.findVariable("relHumidityDD");
        const Nc3Var *vPress = nc.findVariable("seaLevelPressure");
        const Nc3Var *vPressDD = nc.findVariable("seaLevelPressureDD");
        uint8_t pressRef = 1; // PressureRef::Mslp
        if (!vPress) {
            vPress = nc.findVariable("stationPressure");
            vPressDD = nc.findVariable("stationPressureDD");
            pressRef = 2; // PressureRef::Station
        }
        if (!vPress) {
            vPress = nc.findVariable("altimeter");
            vPressDD = nc.findVariable("altimeterDD");
            pressRef = 3; // PressureRef::AltimeterQnh
        }

        const int64_t fallbackNow = nowUtcSec();
        std::unordered_map<std::string, size_t> byStation;
        byStation.reserve(std::min<size_t>(nRecs, 16000u));
        out.reserve(std::min<size_t>(nRecs, 16000u));

        for (uint32_t i = 0; i < nRecs; ++i) {
            const auto latOpt = nc.readRecordDouble(*vLat, i);
            const auto lonOpt = nc.readRecordDouble(*vLon, i);
            if (!latOpt || !lonOpt || !isValidNc3Scalar(*latOpt, vLat) ||
                !isValidNc3Scalar(*lonOpt, vLon)) {
                continue;
            }
            if (!validLatLon(*latOpt, *lonOpt)) continue;

            const auto sidOpt = nc.readRecordString(*vStaId, i);
            if (!sidOpt || sidOpt->empty()) continue;

            double elevM = 0.0;
            bool hasElev = false;
            if (vElev) {
                if (const auto eOpt = nc.readRecordDouble(*vElev, i)) {
                    if (isValidNc3Scalar(*eOpt, vElev) && *eOpt >= -500.0 &&
                        *eOpt <= 9000.0) {
                        elevM = *eOpt;
                        hasElev = true;
                    }
                }
            }

            int64_t obsTs = fallbackNow;
            if (vTime) {
                if (const auto tOpt = nc.readRecordDouble(*vTime, i)) {
                    if (isValidNc3Scalar(*tOpt, vTime) && *tOpt > 946684800.0 &&
                        *tOpt < 4102444800.0) {
                        obsTs = static_cast<int64_t>(*tOpt);
                    }
                }
            }

            StationObs obs;
            obs.stationId = cfg_.cacheKey + ":" + *sidOpt;
            obs.latDeg = *latOpt;
            obs.lonDeg = *lonOpt;
            obs.elevationM = elevM;
            obs.hasElevation = hasElev;
            obs.timestampSec = obsTs;
            obs.qualityTier = cfg_.qualityTier;

            bool hasAny = false;
            if (vTemp && passesNc3DdQc(nc, vTempDD, i)) {
                if (const auto v = nc.readRecordDouble(*vTemp, i)) {
                    if (isValidNc3Scalar(*v, vTemp)) {
                        const double tc = *v - kKelvinOffset;
                        if (tc >= -85.0 && tc <= 65.0) {
                            obs.tempC = tc;
                            hasAny = true;
                        }
                    }
                }
            }
            if (vWind && passesNc3DdQc(nc, vWindDD, i)) {
                if (const auto v = nc.readRecordDouble(*vWind, i)) {
                    if (isValidNc3Scalar(*v, vWind) && *v >= 0.0 &&
                        *v <= 120.0) {
                        obs.windSpeedMs = *v;
                        hasAny = true;
                    }
                }
            }
            if (vWindDir && passesNc3DdQc(nc, vWindDirDD, i)) {
                if (const auto v = nc.readRecordDouble(*vWindDir, i)) {
                    if (isValidNc3Scalar(*v, vWindDir) && *v >= 0.0 &&
                        *v <= 360.0) {
                        obs.windDirDeg = *v;
                    }
                }
            }
            if (vRh && passesNc3DdQc(nc, vRhDD, i)) {
                if (const auto v = nc.readRecordDouble(*vRh, i)) {
                    if (isValidNc3Scalar(*v, vRh) && *v >= 0.0 &&
                        *v <= 100.0) {
                        obs.humidityPct = *v;
                        hasAny = true;
                    }
                }
            }
            if (vPress && passesNc3DdQc(nc, vPressDD, i)) {
                if (const auto v = nc.readRecordDouble(*vPress, i)) {
                    if (isValidNc3Scalar(*v, vPress)) {
                        const double hpa = *v * 0.01;
                        if (hpa >= 600.0 && hpa <= 1090.0) {
                            obs.pressureHpa = hpa;
                            obs.pressureRef = pressRef;
                            hasAny = true;
                        }
                    }
                }
            }

            if (!hasAny) continue;

            const auto it = byStation.find(*sidOpt);
            if (it == byStation.end()) {
                byStation.emplace(*sidOpt, out.size());
                out.push_back(std::move(obs));
            } else {
                StationObs &dst = out[it->second];
                if (obs.timestampSec > dst.timestampSec) {
                    if (!obs.tempC && dst.tempC) obs.tempC = dst.tempC;
                    if (!obs.windSpeedMs && dst.windSpeedMs)
                        obs.windSpeedMs = dst.windSpeedMs;
                    if (!obs.windDirDeg && dst.windDirDeg)
                        obs.windDirDeg = dst.windDirDeg;
                    if (!obs.humidityPct && dst.humidityPct)
                        obs.humidityPct = dst.humidityPct;
                    if (!obs.pressureHpa && dst.pressureHpa)
                        obs.pressureHpa = dst.pressureHpa;
                    dst = std::move(obs);
                } else {
                    if (!dst.tempC && obs.tempC) dst.tempC = obs.tempC;
                    if (!dst.windSpeedMs && obs.windSpeedMs)
                        dst.windSpeedMs = obs.windSpeedMs;
                    if (!dst.windDirDeg && obs.windDirDeg)
                        dst.windDirDeg = obs.windDirDeg;
                    if (!dst.humidityPct && obs.humidityPct)
                        dst.humidityPct = obs.humidityPct;
                    if (!dst.pressureHpa && obs.pressureHpa)
                        dst.pressureHpa = obs.pressureHpa;
                }
            }
        }
        return !out.empty();
    }

  private:
    ExtraMadisConfig cfg_;
};

// ============================================================================
// 3. DWD Germany Synoptic GeoJSON Bulk Snapshot
//    Endpoint: https://opendata.dwd.de/weather/weather_reports/synoptic/germany/geojson/
//    Single .geojson.gz download (~770 Temp, ~580 Wind, ~150 Solar GHI).
// ============================================================================
class DwdSynopticGeojsonProvider final : public IStationProvider {
  public:
    std::string name() const override { return "DWD-Synoptic-DE"; }
    GeoBounds bounds() const override { return GeoBounds{47.0, 55.2, 5.5, 15.5}; }
    bool isGlobal() const override { return false; }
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

    bool fetchHistory(const std::vector<std::string> &, WeatherVar, int64_t,
                      int64_t, const std::string &, std::vector<DataPoint> &,
                      std::function<void(float)>) override {
        return false;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        std::error_code ec;
        fs::create_directories(fs::path(cacheDir) / "dwd_synop", ec);

        const std::string baseUrl =
            "https://opendata.dwd.de/weather/weather_reports/synoptic/germany/"
            "geojson/";
        const std::string idxPath =
            (fs::path(cacheDir) / "dwd_synop" / "index.html").string();
        std::string idxHtml;
        if (!http_utils::httpGetCached(baseUrl, idxPath, 300, idxHtml, 15L)) {
            return false;
        }

        // Find the last .geojson.gz href in the Apache listing
        std::string latestFile;
        size_t pos = 0;
        while ((pos = idxHtml.find("href=\"", pos)) != std::string::npos) {
            pos += 6;
            const size_t end = idxHtml.find('"', pos);
            if (end == std::string::npos) break;
            const std::string href = idxHtml.substr(pos, end - pos);
            if (href.size() > 11 &&
                href.compare(href.size() - 11, 11, ".geojson.gz") == 0) {
                latestFile = href;
            }
            pos = end + 1;
        }
        if (latestFile.empty()) return false;

        const std::string gzPath =
            (fs::path(cacheDir) / "dwd_synop" / "latest.geojson.gz").string();
        std::string gzBytes;
        if (!http_utils::httpGetCached(baseUrl + latestFile, gzPath,
                                       kLiveTtlSec, gzBytes, 30L)) {
            return false;
        }

        std::vector<uint8_t> rawBuf;
        if (!Netcdf3Reader::gunzipBuffer(
                reinterpret_cast<const uint8_t *>(gzBytes.data()),
                gzBytes.size(), rawBuf) ||
            rawBuf.empty()) {
            return false;
        }
        std::string jsonStr(reinterpret_cast<const char *>(rawBuf.data()),
                            rawBuf.size());

        mini_json::JsonValue root;
        if (!mini_json::parseJson(jsonStr, root)) return false;
        const auto *featsVal = root.field("features");
        if (!featsVal || !featsVal->isArray()) return false;

        std::unordered_map<std::string, StationObs> byStation;
        byStation.reserve(1200);
        const int64_t fallbackNow = nowUtcSec();

        for (const auto &feat : *featsVal->asArray()) {
            if (!feat.isObject()) continue;
            const auto *geom = feat.field("geometry");
            const auto *props = feat.field("properties");
            if (!geom || !props || !geom->isObject() || !props->isObject()) {
                continue;
            }
            const auto *coordsVal = geom->field("coordinates");
            if (!coordsVal || !coordsVal->isArray()) continue;
            const auto &coords = *coordsVal->asArray();
            if (coords.size() < 2) continue;

            const double lon = coords[0].asDouble(NAN);
            const double lat = coords[1].asDouble(NAN);
            if (!validLatLon(lat, lon)) continue;

            double elevM = 0.0;
            bool hasElev = false;
            if (coords.size() >= 3 && !coords[2].isNull()) {
                const double e = coords[2].asDouble(NAN);
                if (std::isfinite(e) && e > -500.0 && e < 5000.0) {
                    elevM = e;
                    hasElev = true;
                }
            }

            std::string sid;
            int Y = 0, M = 0, D = 0, h = 0, m = 0;
            double lastHeightM = 2.0;
            int lastPeriodMin = -10;

            std::optional<double> tempC, windMs, windDir, rhPct, pressHpa,
                solarWm2;
            int64_t solarMidTs = 0;

            // Iterate BUFR fields data_000 .. data_139 in sequential order
            // so sensor height (2m vs 0.05m) and integration timePeriod match.
            for (int idx = 0; idx < 140; ++idx) {
                char kBuf[16];
                std::snprintf(kBuf, sizeof(kBuf), "data_%03d", idx);
                const auto *entry = props->field(kBuf);
                if (!entry || !entry->isObject()) continue;

                const auto *snV = entry->field("shortname");
                const auto *valV = entry->field("value");
                if (!snV || !snV->isString() || !valV || valV->isNull()) {
                    continue;
                }
                const std::string &sn = snV->asString();

                if (sn == "wigosLocalIdentifierCharacter" && valV->isString()) {
                    sid = trimStr(valV->asString());
                } else if (sn == "stationNumber" && sid.empty()) {
                    sid = std::to_string(valV->asInt64(0));
                } else if (sn == "year") {
                    Y = static_cast<int>(valV->asInt64(0));
                } else if (sn == "month") {
                    M = static_cast<int>(valV->asInt64(0));
                } else if (sn == "day") {
                    D = static_cast<int>(valV->asInt64(0));
                } else if (sn == "hour") {
                    h = static_cast<int>(valV->asInt64(0));
                } else if (sn == "minute") {
                    m = static_cast<int>(valV->asInt64(0));
                } else if (sn ==
                           "heightOfSensorAboveLocalGroundOrDeckOfMarinePlatform") {
                    const double ht = valV->asDouble(NAN);
                    if (std::isfinite(ht)) lastHeightM = ht;
                } else if (sn == "timePeriod") {
                    lastPeriodMin = static_cast<int>(valV->asInt64(-10));
                } else if (sn == "airTemperature" && !tempC.has_value() &&
                           lastHeightM >= 1.5) {
                    const double k = valV->asDouble(NAN);
                    if (std::isfinite(k)) {
                        const double tc = k - kKelvinOffset;
                        if (tc >= -50.0 && tc <= 55.0) tempC = tc;
                    }
                } else if (sn == "windSpeed" && !windMs.has_value()) {
                    const double ws = valV->asDouble(NAN);
                    if (std::isfinite(ws) && ws >= 0.0 && ws <= 100.0) {
                        windMs = ws;
                    }
                } else if (sn == "windDirection" && !windDir.has_value()) {
                    const double wd = valV->asDouble(NAN);
                    if (std::isfinite(wd) && wd >= 0.0 && wd <= 360.0) {
                        windDir = wd;
                    }
                } else if (sn == "relativeHumidity" && !rhPct.has_value()) {
                    const double rh = valV->asDouble(NAN);
                    if (std::isfinite(rh) && rh >= 0.0 && rh <= 100.0) {
                        rhPct = rh;
                    }
                } else if (sn == "pressureReducedToMeanSeaLevel" &&
                           !pressHpa.has_value()) {
                    const double pa = valV->asDouble(NAN);
                    if (std::isfinite(pa)) {
                        const double hpa = pa * 0.01;
                        if (hpa >= 850.0 && hpa <= 1090.0) pressHpa = hpa;
                    }
                } else if (sn ==
                               "globalSolarRadiationIntegratedOverPeriodSpecified" &&
                           !solarWm2.has_value()) {
                    const double jm2 = valV->asDouble(NAN);
                    if (std::isfinite(jm2)) {
                        const int pSec =
                            (lastPeriodMin != 0)
                                ? std::abs(lastPeriodMin) * 60
                                : 600;
                        int64_t rawTs = fallbackNow;
                        if (Y >= 2000 && M >= 1 && M <= 12 && D >= 1 && D <= 31) {
                            std::tm tm{};
                            tm.tm_year = Y - 1900;
                            tm.tm_mon = M - 1;
                            tm.tm_mday = D;
                            tm.tm_hour = h;
                            tm.tm_min = m;
                            tm.tm_sec = 0;
                            rawTs = timegmUtc(tm);
                        }
                        double wm2 = 0.0;
                        int64_t midTs = rawTs;
                        if (normalizeSolarWm2(jm2 * 0.001, SolarUnit::KjM2,
                                              pSec, rawTs, wm2, midTs)) {
                            solarWm2 = wm2;
                            solarMidTs = midTs;
                        }
                    }
                }
            }

            if (sid.empty()) continue;
            if (!tempC.has_value() && !windMs.has_value() &&
                !solarWm2.has_value() && !rhPct.has_value() &&
                !pressHpa.has_value()) {
                continue;
            }

            int64_t obsTs = fallbackNow;
            if (Y >= 2000 && M >= 1 && M <= 12 && D >= 1 && D <= 31) {
                std::tm tm{};
                tm.tm_year = Y - 1900;
                tm.tm_mon = M - 1;
                tm.tm_mday = D;
                tm.tm_hour = h;
                tm.tm_min = m;
                tm.tm_sec = 0;
                obsTs = timegmUtc(tm);
            }
            auto it = byStation.find(sid);
            if (it == byStation.end()) {
                StationObs obs;
                obs.stationId = "DWD-SYNOP:" + sid;
                obs.latDeg = lat;
                obs.lonDeg = lon;
                obs.elevationM = elevM;
                obs.hasElevation = hasElev;
                obs.timestampSec = obsTs;
                obs.tempC = tempC;
                obs.windSpeedMs = windMs;
                obs.windDirDeg = windDir;
                obs.humidityPct = rhPct;
                obs.pressureHpa = pressHpa;
                if (pressHpa.has_value()) obs.pressureRef = 1; // Mslp
                obs.solarWm2 = solarWm2;
                if (solarWm2.has_value() && solarMidTs > 0) {
                    obs.solarTimestampSec = solarMidTs;
                }
                obs.qualityTier = QualityTier::OfficialNMHS;
                byStation.emplace(sid, std::move(obs));
            } else {
                StationObs &dst = it->second;
                if (obsTs >= dst.timestampSec) {
                    dst.timestampSec = obsTs;
                    if (tempC) dst.tempC = tempC;
                    if (windMs) dst.windSpeedMs = windMs;
                    if (windDir) dst.windDirDeg = windDir;
                    if (rhPct) dst.humidityPct = rhPct;
                    if (pressHpa) dst.pressureHpa = pressHpa;
                    if (solarWm2) {
                        dst.solarWm2 = solarWm2;
                        if (solarMidTs > 0) dst.solarTimestampSec = solarMidTs;
                    }
                } else {
                    if (!dst.tempC && tempC) dst.tempC = tempC;
                    if (!dst.windSpeedMs && windMs) dst.windSpeedMs = windMs;
                    if (!dst.windDirDeg && windDir) dst.windDirDeg = windDir;
                    if (!dst.humidityPct && rhPct) dst.humidityPct = rhPct;
                    if (!dst.pressureHpa && pressHpa)
                        dst.pressureHpa = pressHpa;
                    if (!dst.solarWm2 && solarWm2) dst.solarWm2 = solarWm2;
                }
            }
        }

        out.reserve(byStation.size());
        for (auto &[_, obs] : byStation) {
            out.push_back(std::move(obs));
        }
        return !out.empty();
    }
};

// ============================================================================
// 4. Untapped IEM Global & US Networks Cluster Provider
//    Endpoint: https://mesonet.agron.iastate.edu/api/1/currents.json?network=...
//    Zero overlap with iem_mega_providers.cpp or global_extra_providers.cpp.
// ============================================================================
class IemExtraClusterProvider final : public IStationProvider {
  public:
    IemExtraClusterProvider(std::string providerName, GeoBounds regionBounds,
                            std::vector<std::string> networks, VarMask vars,
                            QualityTier qt = QualityTier::OfficialAviation)
        : name_(std::move(providerName)),
          bounds_(regionBounds),
          networks_(std::move(networks)),
          vars_(vars),
          qt_(qt) {}

    std::string name() const override { return name_; }
    GeoBounds bounds() const override { return bounds_; }
    bool isGlobal() const override { return false; }
    ProviderTier providerTier() const override {
        return ProviderTier::RegionalLazy;
    }
    QualityTier qualityTier() const override { return qt_; }
    VarMask supportedVars() const override { return vars_; }

    bool fetchHistory(const std::vector<std::string> &, WeatherVar, int64_t,
                      int64_t, const std::string &, std::vector<DataPoint> &,
                      std::function<void(float)>) override {
        return false;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        out.clear();
        std::error_code ec;
        fs::create_directories(fs::path(cacheDir) / "iem_100k", ec);

        std::vector<std::vector<StationObs>> perNet(networks_.size());
        runBoundedParallel(networks_.size(), 3, [&](size_t i) {
            const std::string &net = networks_[i];
            const std::string url =
                "https://mesonet.agron.iastate.edu/api/1/currents.json?network=" +
                net;
            const std::string cachePath =
                (fs::path(cacheDir) / "iem_100k" / (net + ".json")).string();
            std::string body;
            if (!http_utils::httpGetCached(url, cachePath, kLiveTtlSec, body,
                                           25L)) {
                return;
            }
            mini_json::JsonValue root;
            if (!mini_json::parseJson(body, root)) return;
            const auto *dataVal = root.field("data");
            if (!dataVal || !dataVal->isArray()) return;

            auto &dst = perNet[i];
            const auto &rows = *dataVal->asArray();
            dst.reserve(rows.size());

            for (const auto &row : rows) {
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

                if (const auto *elevV = row.field("elev");
                    elevV && !elevV->isNull()) {
                    const double e = elevV->asDouble(NAN);
                    if (std::isfinite(e) && e > -500.0 && e < 9000.0) {
                        obs.elevationM = e;
                        obs.hasElevation = true;
                    }
                }
                if (const auto *tsV = row.field("utc_valid");
                    tsV && tsV->isString()) {
                    obs.timestampSec = parseIso8601Utc(tsV->asString());
                }
                if (obs.timestampSec <= 0) obs.timestampSec = nowUtcSec();

                if (const auto *tmpV = row.field("tmpf");
                    tmpV && !tmpV->isNull()) {
                    const double f = tmpV->asDouble(NAN);
                    if (std::isfinite(f)) {
                        const double c = (f - 32.0) * (5.0 / 9.0);
                        if (c >= -85.0 && c <= 65.0) obs.tempC = c;
                    }
                }
                if (const auto *skntV = row.field("sknt");
                    skntV && !skntV->isNull()) {
                    const double kt = skntV->asDouble(NAN);
                    if (std::isfinite(kt) && kt >= 0.0 && kt <= 220.0) {
                        obs.windSpeedMs = kt * kKnotsToMs;
                    }
                }
                if (const auto *drctV = row.field("drct");
                    drctV && !drctV->isNull()) {
                    const double deg = drctV->asDouble(NAN);
                    if (std::isfinite(deg) && deg >= 0.0 && deg <= 360.0) {
                        obs.windDirDeg = deg;
                    }
                }
                if (const auto *rhV = row.field("relh");
                    rhV && !rhV->isNull()) {
                    const double rh = rhV->asDouble(NAN);
                    if (std::isfinite(rh) && rh >= 0.0 && rh <= 100.0) {
                        obs.humidityPct = rh;
                    }
                }
                if (const auto *mslpV = row.field("mslp");
                    mslpV && !mslpV->isNull()) {
                    const double p = mslpV->asDouble(NAN);
                    if (std::isfinite(p) && p >= 800.0 && p <= 1100.0) {
                        obs.pressureHpa = p;
                        obs.pressureRef = 1; // PressureRef::Mslp
                    }
                }

                if (obs.tempC.has_value() || obs.windSpeedMs.has_value() ||
                    obs.humidityPct.has_value() || obs.pressureHpa.has_value()) {
                    dst.push_back(std::move(obs));
                }
            }
        });

        for (auto &vec : perNet) {
            for (auto &obs : vec) out.push_back(std::move(obs));
        }
        return !out.empty();
    }

  private:
    std::string name_;
    GeoBounds bounds_;
    std::vector<std::string> networks_;
    VarMask vars_;
    QualityTier qt_;
};

} // namespace

void registerExtra100kProviders(StationProviderPool &pool) {
    const VarMask kTw =
        VarMask::Temp | VarMask::Wind | VarMask::Humidity | VarMask::Pressure;

    // ------------------------------------------------------------------------
    // 1. ItaliaMeteo MeteoHub — 17/20 official regional networks + MNW
    //    (dpcn-abruzzo, dpcn-sardegna, dpcn-valledaosta absent from MeteoHub)
    // ------------------------------------------------------------------------
    pool.addProvider(std::make_shared<ItaliaMeteoHubProvider>());

    // ------------------------------------------------------------------------
    // 2. Additional NOAA MADIS Public1 NetCDF-3 Surface Feeds
    // ------------------------------------------------------------------------
    pool.addProvider(std::make_shared<ExtraMadisProvider>(ExtraMadisConfig{
        "NOAA MADIS RWIS",
        "madis_rwis",
        "https://madis-data.ncep.noaa.gov/madisPublic1/data/LDAD/rwis/netCDF/",
        GeoBounds{24.0, 72.0, -170.0, -52.0},
        kTw,
        QualityTier::OfficialNMHS,
        30L,
    }));

    pool.addProvider(std::make_shared<ExtraMadisProvider>(ExtraMadisConfig{
        "NOAA MADIS HF-METAR",
        "madis_hfmetar",
        "https://madis-data.ncep.noaa.gov/madisPublic1/data/LDAD/hfmetar/netCDF/",
        GeoBounds{15.0, 72.0, -170.0, -52.0},
        VarMask::Temp | VarMask::Wind | VarMask::Pressure,
        QualityTier::OfficialAviation,
        30L,
    }));

    pool.addProvider(std::make_shared<ExtraMadisProvider>(ExtraMadisConfig{
        "NOAA MADIS NEPP",
        "madis_nepp",
        "https://madis-data.ncep.noaa.gov/madisPublic1/data/LDAD/nepp/netCDF/",
        GeoBounds{24.0, 50.0, -126.0, -66.0},
        VarMask::Temp | VarMask::Wind,
        QualityTier::OfficialNMHS,
        25L,
    }));

    // ------------------------------------------------------------------------
    // 3. DWD Germany Synoptic GeoJSON Bulk Snapshot (~771T, 583W, 153S)
    // ------------------------------------------------------------------------
    pool.addProvider(std::make_shared<DwdSynopticGeojsonProvider>());

    // ------------------------------------------------------------------------
    // 4. Untapped IEM Global & US ASOS / COOP Regional Lazy Clusters
    // ------------------------------------------------------------------------
    pool.addProvider(std::make_shared<IemExtraClusterProvider>(
        "IEM-ASOS-US-West", GeoBounds{31.0, 49.5, -125.0, -102.0},
        std::vector<std::string>{"AZ_ASOS", "CO_ASOS", "ID_ASOS", "MT_ASOS",
                                 "NM_ASOS", "NV_ASOS", "OR_ASOS", "UT_ASOS",
                                 "WA_ASOS", "WY_ASOS"},
        kTw, QualityTier::OfficialAviation));

    pool.addProvider(std::make_shared<IemExtraClusterProvider>(
        "IEM-ASOS-US-Central", GeoBounds{25.5, 49.5, -106.8, -86.5},
        std::vector<std::string>{"AR_ASOS", "IA_ASOS", "IL_ASOS", "KS_ASOS",
                                 "LA_ASOS", "MN_ASOS", "MO_ASOS", "MS_ASOS",
                                 "ND_ASOS", "NE_ASOS", "OK_ASOS", "SD_ASOS",
                                 "TX_ASOS", "WI_ASOS"},
        kTw, QualityTier::OfficialAviation));

    pool.addProvider(std::make_shared<IemExtraClusterProvider>(
        "IEM-ASOS-US-East", GeoBounds{24.2, 47.6, -90.5, -66.8},
        std::vector<std::string>{
            "AL_ASOS", "CT_ASOS", "DE_ASOS", "FL_ASOS", "GA_ASOS", "IN_ASOS",
            "KY_ASOS", "MA_ASOS", "MD_ASOS", "ME_ASOS", "MI_ASOS", "NC_ASOS",
            "NH_ASOS", "NJ_ASOS", "NY_ASOS", "OH_ASOS", "PA_ASOS", "RI_ASOS",
            "SC_ASOS", "TN_ASOS", "VA_ASOS", "VT_ASOS", "WV_ASOS"},
        kTw, QualityTier::OfficialAviation));

    pool.addProvider(std::make_shared<IemExtraClusterProvider>(
        "IEM-ASOS-US-AK-HI-Terr", GeoBounds{-15.0, 72.0, -179.0, -64.0},
        std::vector<std::string>{"AK_ASOS", "AS_ASOS", "GU_ASOS", "HI_ASOS",
                                 "PR_ASOS", "VI_ASOS"},
        kTw, QualityTier::OfficialAviation));

    pool.addProvider(std::make_shared<IemExtraClusterProvider>(
        "IEM-ASOS-Europe", GeoBounds{34.0, 72.0, -25.0, 50.0},
        std::vector<std::string>{
            "AL__ASOS", "AM__ASOS", "AT__ASOS", "AZ__ASOS", "BA__ASOS",
            "BE__ASOS", "BG__ASOS", "BY__ASOS", "CH__ASOS", "CY__ASOS",
            "CZ__ASOS", "DE__ASOS", "DK__ASOS", "EE__ASOS", "ES__ASOS",
            "FI__ASOS", "FR__ASOS", "GB__ASOS", "GE__ASOS", "GI__ASOS",
            "GR__ASOS", "HR__ASOS", "HU__ASOS", "IE__ASOS", "IS__ASOS",
            "IT__ASOS", "LT__ASOS", "LU__ASOS", "LV__ASOS", "MD__ASOS",
            "MK__ASOS", "NL__ASOS", "NO__ASOS", "PL__ASOS", "PT__ASOS",
            "RO__ASOS", "RS__ASOS", "SE__ASOS", "SI__ASOS", "SK__ASOS",
            "SY__ASOS", "UN__ASOS"},
        kTw, QualityTier::OfficialAviation));

    pool.addProvider(std::make_shared<IemExtraClusterProvider>(
        "IEM-ASOS-Asia-MiddleEast-Extra", GeoBounds{-10.0, 55.0, 28.0, 155.0},
        std::vector<std::string>{
            "BD__ASOS", "BH__ASOS", "BI__ASOS", "BT__ASOS", "FM__ASOS",
            "HK__ASOS", "IL__ASOS", "IQ__ASOS", "IR__ASOS", "JO__ASOS",
            "KG__ASOS", "KH__ASOS", "KW__ASOS", "LA__ASOS", "LK__ASOS",
            "MM__ASOS", "MN__ASOS", "MP__ASOS", "MR__ASOS", "MV__ASOS",
            "NP__ASOS", "OM__ASOS", "PG__ASOS", "PK__ASOS", "QA__ASOS",
            "RW__ASOS", "SC__ASOS", "SG__ASOS", "SO__ASOS", "TJ__ASOS",
            "TM__ASOS", "TW__ASOS", "UG__ASOS", "UZ__ASOS", "YE__ASOS"},
        kTw, QualityTier::OfficialAviation));

    pool.addProvider(std::make_shared<IemExtraClusterProvider>(
        "IEM-ASOS-Africa-Extra", GeoBounds{-36.0, 38.0, -26.0, 58.0},
        std::vector<std::string>{
            "BF__ASOS", "BJ__ASOS", "BW__ASOS", "CD__ASOS", "CF__ASOS",
            "CG__ASOS", "CI__ASOS", "CM__ASOS", "CV__ASOS", "GA__ASOS",
            "GH__ASOS", "GM__ASOS", "GN__ASOS", "GQ__ASOS", "GW__ASOS",
            "KM__ASOS", "LR__ASOS", "LY__ASOS", "MG__ASOS", "ML__ASOS",
            "MW__ASOS", "MZ__ASOS", "NA__ASOS", "NE__ASOS", "SH__ASOS",
            "SL__ASOS", "SN__ASOS", "ST__ASOS", "SZ__ASOS", "TD__ASOS",
            "TG__ASOS", "ZM__ASOS", "ZW__ASOS"},
        kTw, QualityTier::OfficialAviation));

    pool.addProvider(std::make_shared<IemExtraClusterProvider>(
        "IEM-ASOS-Carib-CentralAm", GeoBounds{-56.0, 82.0, -100.0, -20.0},
        std::vector<std::string>{
            "AG__ASOS", "AI__ASOS", "AN__ASOS", "AW__ASOS", "BB__ASOS",
            "BM__ASOS", "BS__ASOS", "BZ__ASOS", "CR__ASOS", "CU__ASOS",
            "DM__ASOS", "DO__ASOS", "FK__ASOS", "GD__ASOS", "GL__ASOS",
            "GP__ASOS", "GT__ASOS", "GY__ASOS", "HN__ASOS", "HT__ASOS",
            "JM__ASOS", "KN__ASOS", "KY__ASOS", "LC__ASOS", "NI__ASOS",
            "PA__ASOS", "SR__ASOS", "SV__ASOS", "TC__ASOS", "TT__ASOS",
            "VC__ASOS", "VG__ASOS"},
        kTw, QualityTier::OfficialAviation));

    pool.addProvider(std::make_shared<IemExtraClusterProvider>(
        "IEM-ASOS-Oceania-Pacific", GeoBounds{-90.0, 20.0, -180.0, 180.0},
        std::vector<std::string>{"AQ__ASOS", "CK__ASOS", "FJ__ASOS", "MH__ASOS",
                                 "MU__ASOS", "NC__ASOS", "NF__ASOS", "PF__ASOS",
                                 "SB__ASOS", "TO__ASOS", "VU__ASOS", "WS__ASOS"},
        kTw, QualityTier::OfficialAviation));

    pool.addProvider(std::make_shared<IemExtraClusterProvider>(
        "IEM-COOP-Extra", GeoBounds{17.5, 42.5, -125.0, -64.0},
        std::vector<std::string>{"CA_COOP", "CO_COOP", "PR_COOP", "VI_COOP",
                                 "DC_COOP", "NSTLFLUX"},
        VarMask::Temp | VarMask::Wind, QualityTier::OfficialNMHS));
}
