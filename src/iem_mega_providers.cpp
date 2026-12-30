#include "iem_mega_providers.hpp"

#include "http_utils.hpp"
#include "mini_json.hpp"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <filesystem>
#include <memory>
#include <optional>
#include <string>
#include <thread>
#include <unordered_map>
#include <utility>
#include <vector>

namespace fs = std::filesystem;

namespace {

constexpr int kLiveTtlSec = 15 * 60;
constexpr double kKnotsToMs = 0.514444;

int64_t timegmUtc(std::tm &tmUtc) {
#if defined(_WIN32)
    return static_cast<int64_t>(_mkgmtime(&tmUtc));
#else
    return static_cast<int64_t>(timegm(&tmUtc));
#endif
}

int64_t nowUtcSec() {
    return static_cast<int64_t>(std::time(nullptr));
}

int64_t parseIso8601Utc(const std::string &iso) {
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

    for (size_t i = 16; i < iso.size(); ++i) {
        const char c = iso[i];
        if (c == 'Z' || c == 'z') {
            break;
        }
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

bool validLatLon(double lat, double lon) {
    if (!std::isfinite(lat) || !std::isfinite(lon)) return false;
    if (lat < -90.0 || lat > 90.0 || lon < -180.0 || lon > 180.0) return false;
    if (std::abs(lat) < 1e-6 && std::abs(lon) < 1e-6) return false;
    return true;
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
// 1. Generic IEM Currents Network Cluster Provider
//    Endpoint: https://mesonet.agron.iastate.edu/api/1/currents.json?network=...
//    Supports StartupBackbone (e.g. WMO_BUFR_SRF, USCRN, SCAN) and
//    RegionalLazy clusters (DCP, COOP, remaining RWIS, CA/Intl ASOS).
// ============================================================================
class IemMegaClusterProvider final : public IStationProvider {
  public:
    IemMegaClusterProvider(std::string providerName, GeoBounds regionBounds,
                           std::vector<std::string> networks, VarMask vars,
                           ProviderTier tier = ProviderTier::RegionalLazy,
                           QualityTier qt = QualityTier::OfficialNMHS,
                           bool globalFlag = false,
                           long timeoutSec = 25L)
        : name_(std::move(providerName)),
          bounds_(regionBounds),
          networks_(std::move(networks)),
          vars_(vars),
          tier_(tier),
          qt_(qt),
          global_(globalFlag),
          timeoutSec_(timeoutSec) {}

    std::string name() const override { return name_; }
    GeoBounds bounds() const override { return bounds_; }
    bool isGlobal() const override { return global_; }
    ProviderTier providerTier() const override { return tier_; }
    QualityTier qualityTier() const override { return qt_; }
    VarMask supportedVars() const override { return vars_; }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        std::vector<std::vector<StationObs>> perNet(networks_.size());
        // Keep concurrency gentle (<= 3) to avoid IEM rate-limiting.
        runBoundedParallel(networks_.size(), 3, [&](size_t i) {
            const std::string &net = networks_[i];
            const std::string url =
                "https://mesonet.agron.iastate.edu/api/1/currents.json?network=" +
                net;
            const std::string cachePath =
                (fs::path(cacheDir) / "iem_mega" / (net + ".json")).string();
            std::string body;
            if (!http_utils::httpGetCached(url, cachePath, kLiveTtlSec, body,
                                           timeoutSec_)) {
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
                if (obs.timestampSec <= 0) continue;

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
                if (const auto *sradV = row.field("srad");
                    sradV && !sradV->isNull()) {
                    const double sr = sradV->asDouble(NAN);
                    double wm2 = 0.0;
                    int64_t midTs = obs.timestampSec;
                    if (normalizeSolarWm2(sr, SolarUnit::Wm2, 60,
                                          obs.timestampSec, wm2, midTs)) {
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
    ProviderTier tier_;
    QualityTier qt_;
    bool global_{false};
    long timeoutSec_{25L};
};

// ============================================================================
// 2. Full ECCC Canada SWOB-Realtime Multi-Page Provider
//    Endpoint: https://api.weather.gc.ca/collections/swob-realtime/items
//    Queries the most recent completed top-of-the-hour 5-minute window
//    (HH:00:00Z/HH:05:00Z) across pages of limit=2500 and deduplicates by
//    msc_id-value to capture ~1,180+ official Canadian stations cleanly in
//    2-3 fast requests without drowning in 1-minute repeats.
// ============================================================================
class EcccCanadaSwobProvider final : public IStationProvider {
  public:
    std::string name() const override { return "Canada-ECCC-SWOB"; }
    GeoBounds bounds() const override {
        return GeoBounds{41.5, 83.5, -141.5, -52.0};
    }
    bool isGlobal() const override { return false; }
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
        // Pick the latest completed UTC top-of-the-hour (at least 15 min ago
        // so hourly synoptic reports have arrived).
        const int64_t refSec = nowUtcSec() - 15 * 60;
        const int64_t topHrSec = (refSec / 3600) * 3600;
        const int64_t endHrSec = topHrSec + 5 * 60;

        auto fmtUtc = [](int64_t sec) -> std::string {
            std::time_t tt = static_cast<std::time_t>(sec);
            std::tm tmUtc{};
#if defined(_WIN32)
            gmtime_s(&tmUtc, &tt);
#else
            gmtime_r(&tt, &tmUtc);
#endif
            char buf[32];
            std::snprintf(buf, sizeof(buf), "%04d-%02d-%02dT%02d:%02d:%02dZ",
                          tmUtc.tm_year + 1900, tmUtc.tm_mon + 1,
                          tmUtc.tm_mday, tmUtc.tm_hour, tmUtc.tm_min,
                          tmUtc.tm_sec);
            return std::string(buf);
        };

        const std::string startIso = fmtUtc(topHrSec);
        const std::string endIso = fmtUtc(endHrSec);
        const std::string dtRange = startIso + "/" + endIso;
        const std::string hourTag =
            startIso.substr(0, 4) + startIso.substr(5, 2) +
            startIso.substr(8, 2) + "_" + startIso.substr(11, 2);

        std::unordered_map<std::string, StationObs> byStation;
        constexpr int kPageLimit = 2500;
        constexpr int kMaxPages = 4;

        for (int page = 0; page < kMaxPages; ++page) {
            const int offset = page * kPageLimit;
            const std::string url =
                "https://api.weather.gc.ca/collections/swob-realtime/items"
                "?f=json&limit=" +
                std::to_string(kPageLimit) +
                "&offset=" + std::to_string(offset) +
                "&datetime=" + dtRange;
            const std::string cachePath =
                (fs::path(cacheDir) / "eccc_swob" /
                 ("swob_" + hourTag + "_p" + std::to_string(page) + ".json"))
                    .string();

            std::string body;
            if (!http_utils::httpGetCached(url, cachePath, kLiveTtlSec, body,
                                           30L)) {
                break;
            }
            mini_json::JsonValue root;
            if (!mini_json::parseJson(body, root)) break;
            const auto *featsVal = root.field("features");
            if (!featsVal || !featsVal->isArray()) break;
            const auto &feats = *featsVal->asArray();

            for (const auto &feat : feats) {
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

                std::string sid;
                if (const auto *v = props->field("msc_id-value");
                    v && !v->isNull()) {
                    sid = v->isString() ? v->asString()
                                        : std::to_string(v->asInt64(0));
                }
                if (sid.empty()) {
                    if (const auto *v = props->field("tc_id-value");
                        v && v->isString()) {
                        sid = v->asString();
                    }
                }
                if (sid.empty()) {
                    if (const auto *v = props->field("wmo_synop_id-value");
                        v && !v->isNull()) {
                        sid = v->isString() ? v->asString()
                                            : std::to_string(v->asInt64(0));
                    }
                }
                if (sid.empty()) continue;

                int64_t ts = 0;
                if (const auto *dtV = props->field("date_tm-value");
                    dtV && dtV->isString()) {
                    ts = parseIso8601Utc(dtV->asString());
                }
                if (ts <= 0) ts = topHrSec;

                auto it = byStation.find(sid);
                if (it != byStation.end() && it->second.timestampSec >= ts &&
                    it->second.tempC.has_value() &&
                    it->second.windSpeedMs.has_value()) {
                    continue;
                }

                StationObs obs;
                if (it != byStation.end()) {
                    obs = it->second;
                } else {
                    obs.stationId = "ECCC:" + sid;
                    obs.latDeg = lat;
                    obs.lonDeg = lon;
                    if (coords.size() >= 3 && !coords[2].isNull()) {
                        const double elev = coords[2].asDouble(NAN);
                        if (std::isfinite(elev) && elev > -500.0 &&
                            elev < 9000.0) {
                            obs.elevationM = elev;
                            obs.hasElevation = true;
                        }
                    }
                    obs.qualityTier = QualityTier::OfficialNMHS;
                }
                if (ts > obs.timestampSec) obs.timestampSec = ts;

                auto readFirstDouble = [&](std::initializer_list<const char *> keys,
                                           double &valOut) -> bool {
                    for (const char *k : keys) {
                        if (const auto *v = props->field(k);
                            v && !v->isNull()) {
                            const double x = v->asDouble(NAN);
                            if (std::isfinite(x)) {
                                valOut = x;
                                return true;
                            }
                        }
                    }
                    return false;
                };

                double v = 0.0;
                if (readFirstDouble({"air_temp", "avg_air_temp_pst1hr"}, v) &&
                    v >= -75.0 && v <= 55.0) {
                    obs.tempC = v;
                }
                // ECCC SWOB wind speed UOM is km/h -> convert to m/s
                if (readFirstDouble({"avg_wnd_spd_10m_pst10mts",
                                     "avg_wnd_spd_10m_pst2mts",
                                     "avg_wnd_spd_10m_pst1hr",
                                     "avg_wnd_spd_pst10mts"},
                                    v) &&
                    v >= 0.0 && v <= 350.0) {
                    obs.windSpeedMs = v / 3.6;
                }
                if (readFirstDouble({"avg_wnd_dir_10m_pst10mts",
                                     "avg_wnd_dir_10m_pst2mts",
                                     "avg_wnd_dir_10m_pst1hr"},
                                    v) &&
                    v >= 0.0 && v <= 360.0) {
                    obs.windDirDeg = v;
                }
                if (readFirstDouble({"rel_hum", "avg_rel_hum_pst1hr"}, v) &&
                    v >= 0.0 && v <= 100.0) {
                    obs.humidityPct = v;
                }
                if (readFirstDouble({"mslp"}, v) &&
                    v >= 800.0 && v <= 1090.0) {
                    obs.pressureHpa = v;
                    obs.pressureRef = 1; // PressureRef::Mslp
                } else if (readFirstDouble({"stn_pres"}, v) &&
                           v >= 600.0 && v <= 1090.0) {
                    obs.pressureHpa = v;
                    obs.pressureRef = 2; // PressureRef::Station
                }

                if (obs.tempC.has_value() || obs.windSpeedMs.has_value() ||
                    obs.humidityPct.has_value() || obs.pressureHpa.has_value()) {
                    byStation[sid] = std::move(obs);
                }
            }

            if (static_cast<int>(feats.size()) < kPageLimit) {
                break;
            }
        }

        size_t added = 0;
        for (auto &[_, obs] : byStation) {
            out.push_back(std::move(obs));
            ++added;
        }
        return added > 0;
    }
};

} // namespace

void registerIemMegaProviders(StationProviderPool &pool) {
    const VarMask kT = VarMask::Temp;
    const VarMask kTw =
        VarMask::Temp | VarMask::Wind | VarMask::Humidity | VarMask::Pressure;
    const VarMask kTws = kTw | VarMask::SolarGhi;

    // ------------------------------------------------------------------------
    // 1. Global WMO BUFR Surface SYNOP Backbone (~5,960 Temp, ~5,880 Wind)
    // ------------------------------------------------------------------------
    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-WMO-BUFR-Global", GeoBounds{-90.0, 90.0, -180.0, 180.0},
        std::vector<std::string>{"WMO_BUFR_SRF"}, kTw,
        ProviderTier::StartupBackbone, QualityTier::OfficialNMHS, true, 30L));

    // ------------------------------------------------------------------------
    // 2. Solar-Bearing Research / Ag Mesonets (StartupBackbone)
    //    - USCRN: US Climate Reference Network (~143T, 130W, 130 Solar GHI)
    //    - SCAN + OT + VTWAC: Soil Climate Analysis Network & Misc (~217T, 31 Solar)
    // ------------------------------------------------------------------------
    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-USCRN-Solar", GeoBounds{18.0, 72.0, -170.0, -64.0},
        std::vector<std::string>{"USCRN"}, kTws, ProviderTier::StartupBackbone,
        QualityTier::ReferencePyranometer, false, 25L));

    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-SCAN-AgMesonet", GeoBounds{17.5, 72.0, -170.0, -64.0},
        std::vector<std::string>{"SCAN", "OT", "VTWAC"}, kTws,
        ProviderTier::StartupBackbone, QualityTier::OfficialNMHS, false, 25L));

    // ------------------------------------------------------------------------
    // 3. IEM DCP / HADS Regional Lazy Clusters (US, Canada, Mexico, Caribbean)
    //    + Remaining US RWIS states NOT in global_extra_providers.cpp
    //    (~5,800+ Temp, ~3,100+ Wind, ~1,650+ Solar GHI across 95+ networks)
    // ------------------------------------------------------------------------
    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-DCP-PacificNW", GeoBounds{41.5, 49.5, -125.0, -110.5},
        std::vector<std::string>{"WA_DCP", "OR_DCP", "ID_DCP"}, kTws));

    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-DCP-California-SW", GeoBounds{31.0, 42.5, -124.8, -102.5},
        std::vector<std::string>{"CA_DCP", "NV_DCP", "AZ_DCP", "UT_DCP",
                                 "NM_DCP"},
        kTws, ProviderTier::RegionalLazy, QualityTier::OfficialNMHS, false,
        30L));

    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-DCP-Rockies", GeoBounds{36.8, 49.5, -116.5, -101.5},
        std::vector<std::string>{"MT_DCP", "WY_DCP", "CO_DCP"}, kTws));

    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-DCP-Plains-Midwest", GeoBounds{34.5, 49.5, -104.5, -86.5},
        std::vector<std::string>{"ND_DCP", "SD_DCP", "NE_DCP", "KS_DCP",
                                 "MN_DCP", "IA_DCP", "MO_DCP", "WI_DCP",
                                 "IL_DCP"},
        kTws));

    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-DCP-SouthCentral", GeoBounds{25.5, 37.5, -107.0, -88.0},
        std::vector<std::string>{"TX_DCP", "OK_DCP", "AR_DCP", "LA_DCP",
                                 "AR_RWIS"},
        kTws, ProviderTier::RegionalLazy, QualityTier::OfficialNMHS, false,
        30L));

    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-DCP-GreatLakes-Ohio", GeoBounds{36.2, 48.5, -90.5, -77.5},
        std::vector<std::string>{"MI_DCP", "IN_DCP", "OH_DCP", "KY_DCP",
                                 "WV_DCP", "TN_DCP"},
        kTws));

    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-DCP-Southeast", GeoBounds{24.2, 36.8, -91.8, -75.0},
        std::vector<std::string>{"MS_DCP", "AL_DCP", "GA_DCP", "FL_DCP",
                                 "SC_DCP", "NC_DCP", "VA_DCP"},
        kTws));

    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-DCP-Northeast", GeoBounds{37.8, 47.6, -80.8, -66.8},
        std::vector<std::string>{"PA_DCP", "NY_DCP", "MD_DCP", "DE_DCP",
                                 "NJ_DCP", "CT_DCP", "RI_DCP", "MA_DCP",
                                 "VT_DCP", "NH_DCP", "ME_DCP", "DE_RWIS"},
        kTws));

    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-DCP-Alaska", GeoBounds{51.0, 72.0, -170.0, -130.0},
        std::vector<std::string>{"AK_DCP", "AK_COOP"}, kTws));

    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-DCP-Hawaii", GeoBounds{18.5, 22.8, -161.0, -154.5},
        std::vector<std::string>{"HI_DCP", "HI_COOP"}, kTws));

    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-DCP-Caribbean-CentralAm", GeoBounds{12.5, 20.0, -90.5, -64.0},
        std::vector<std::string>{"PR_DCP", "VI_DCP", "HN__DCP", "SV__DCP"},
        kTws));

    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-DCP-Canada", GeoBounds{41.5, 70.0, -141.5, -52.0},
        std::vector<std::string>{"CA_AB_DCP", "CA_BC_DCP", "CA_MB_DCP",
                                 "CA_NB_DCP", "CA_ON_DCP", "CA_SK_DCP",
                                 "CA_YT_DCP"},
        kTws));

    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-DCP-Mexico", GeoBounds{14.0, 33.0, -118.5, -86.0},
        std::vector<std::string>{
            "MX_BJ_DCP", "MX_BR_DCP", "MX_CH_DCP", "MX_CI_DCP", "MX_CL_DCP",
            "MX_CM_DCP", "MX_CP_DCP", "MX_DF_DCP", "MX_DR_DCP", "MX_GJ_DCP",
            "MX_GR_DCP", "MX_HD_DCP", "MX_JL_DCP", "MX_MR_DCP", "MX_MX_DCP",
            "MX_NL_DCP", "MX_NR_DCP", "MX_OX_DCP", "MX_PB_DCP", "MX_QO_DCP",
            "MX_QR_DCP", "MX_SN_DCP", "MX_SO_DCP", "MX_TL_DCP", "MX_TP_DCP",
            "MX_VC_DCP", "MX_YC_DCP", "MX_ZC_DCP"},
        kTws));

    // ------------------------------------------------------------------------
    // 4. US NWS COOP Regional Lazy Clusters (~1,500+ live Temp stations)
    // ------------------------------------------------------------------------
    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-COOP-West", GeoBounds{31.0, 49.5, -125.0, -102.0},
        std::vector<std::string>{"WA_COOP", "OR_COOP", "ID_COOP", "NV_COOP",
                                 "AZ_COOP", "UT_COOP", "NM_COOP", "MT_COOP",
                                 "WY_COOP"},
        kT));

    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-COOP-Central", GeoBounds{25.5, 49.5, -104.5, -87.0},
        std::vector<std::string>{"ND_COOP", "SD_COOP", "NE_COOP", "KS_COOP",
                                 "OK_COOP", "TX_COOP", "MN_COOP", "IA_COOP",
                                 "MO_COOP", "AR_COOP", "LA_COOP", "WI_COOP",
                                 "IL_COOP"},
        kT));

    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-COOP-East", GeoBounds{24.2, 47.6, -90.5, -66.8},
        std::vector<std::string>{"MI_COOP", "IN_COOP", "OH_COOP", "KY_COOP",
                                 "TN_COOP", "MS_COOP", "AL_COOP", "GA_COOP",
                                 "FL_COOP", "SC_COOP", "NC_COOP", "VA_COOP",
                                 "WV_COOP", "MD_COOP", "DE_COOP", "PA_COOP",
                                 "NJ_COOP", "NY_COOP", "CT_COOP", "RI_COOP",
                                 "MA_COOP", "VT_COOP", "NH_COOP", "ME_COOP"},
        kT));

    // ------------------------------------------------------------------------
    // 5. Canada & International ASOS Gap-Filling Regional Lazy Clusters
    // ------------------------------------------------------------------------
    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-ASOS-Canada", GeoBounds{41.5, 83.5, -141.5, -52.0},
        std::vector<std::string>{"CA_AB_ASOS", "CA_ASOS", "CA_BC_ASOS",
                                 "CA_MB_ASOS", "CA_NB_ASOS", "CA_NF_ASOS",
                                 "CA_NS_ASOS", "CA_NT_ASOS", "CA_NU_ASOS",
                                 "CA_ON_ASOS", "CA_PE_ASOS", "CA_QC_ASOS",
                                 "CA_SK_ASOS", "CA_YT_ASOS"},
        kTw, ProviderTier::RegionalLazy, QualityTier::OfficialAviation));

    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-ASOS-SouthAmerica", GeoBounds{-56.0, 13.5, -82.0, -34.0},
        std::vector<std::string>{"AR__ASOS", "BR__ASOS", "CL__ASOS", "CO__ASOS",
                                 "PE__ASOS", "EC__ASOS", "UY__ASOS", "PY__ASOS",
                                 "BO__ASOS", "VE__ASOS"},
        kTw, ProviderTier::RegionalLazy, QualityTier::OfficialAviation));

    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-ASOS-Africa", GeoBounds{-35.5, 37.5, -18.0, 52.0},
        std::vector<std::string>{"ZA__ASOS", "EG__ASOS", "MA__ASOS", "DZ__ASOS",
                                 "TN__ASOS", "KE__ASOS", "NG__ASOS", "ET__ASOS",
                                 "TZ__ASOS", "AO__ASOS"},
        kTw, ProviderTier::RegionalLazy, QualityTier::OfficialAviation));

    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-ASOS-Asia-MiddleEast", GeoBounds{-11.0, 72.0, 26.0, 150.0},
        std::vector<std::string>{"IN__ASOS", "CN__ASOS", "JP__ASOS", "KR__ASOS",
                                 "TH__ASOS", "VN__ASOS", "ID__ASOS", "MY__ASOS",
                                 "PH__ASOS", "SA__ASOS", "AE__ASOS", "TR__ASOS",
                                 "KZ__ASOS", "RU__ASOS"},
        kTw, ProviderTier::RegionalLazy, QualityTier::OfficialAviation));

    pool.addProvider(std::make_shared<IemMegaClusterProvider>(
        "IEM-ASOS-Oceania", GeoBounds{-48.0, -8.0, 112.0, 180.0},
        std::vector<std::string>{"AU__ASOS", "NZ__ASOS"}, kTw,
        ProviderTier::RegionalLazy, QualityTier::OfficialAviation));

    // ------------------------------------------------------------------------
    // 6. Full ECCC Canada SWOB-Realtime Multi-Page Provider (~1,180+ stations)
    // ------------------------------------------------------------------------
    pool.addProvider(std::make_shared<EcccCanadaSwobProvider>());
}
