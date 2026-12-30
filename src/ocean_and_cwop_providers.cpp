#include "ocean_and_cwop_providers.hpp"

#include <atomic>
#include <thread>

#include "http_utils.hpp"

#include <arpa/inet.h>
#include <cerrno>
#include <fcntl.h>
#include <netdb.h>
#include <poll.h>
#include <sys/socket.h>
#include <sys/types.h>
#include <unistd.h>

#include <algorithm>
#include <chrono>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <iostream>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace fs = std::filesystem;

namespace {

constexpr int kObsCacheTtlSec = 900; // 15 minutes
constexpr double kMphToMs = 0.44704;
constexpr double kKnotsToMs = 0.514444;
constexpr double kHundredthInchToMm = 0.254;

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

// Parses ISO-8601 UTC timestamp like "2026-12-27T08:41:00Z".
int64_t parseIsoUtc(std::string_view sv) {
    const std::string s = trim(sv);
    if (s.size() < 19) return 0;
    int y = 0, mo = 0, d = 0, hh = 0, mm = 0, ss = 0;
    if (std::sscanf(s.c_str(), "%4d-%2d-%2dT%2d:%2d:%2d", &y, &mo, &d, &hh,
                    &mm, &ss) != 6) {
        return 0;
    }
    std::tm tm{};
    tm.tm_year = y - 1900;
    tm.tm_mon = mo - 1;
    tm.tm_mday = d;
    tm.tm_hour = hh;
    tm.tm_min = mm;
    tm.tm_sec = ss;
    return static_cast<int64_t>(timegm(&tm));
}

bool validLatLon(double lat, double &lon) {
    if (!std::isfinite(lat) || !std::isfinite(lon)) return false;
    if (lon > 180.0 && lon <= 360.0) lon -= 360.0;
    if (lat < -90.0 || lat > 90.0 || lon < -180.0 || lon > 180.0) return false;
    // Reject exact (0, 0) null-island placeholders.
    if (std::abs(lat) < 1e-6 && std::abs(lon) < 1e-6) return false;
    return true;
}

// ============================================================================
// 1. NOAA OSMC ERDDAP Oceans (Global Ships, Buoys & CO-OPS Coastal Met)
// ============================================================================
// Endpoint verified live:
//   https://osmc.noaa.gov/erddap/tabledap/OSMC_30day.csv?
//   platform_code,latitude,longitude,time,atmp,windspd,winddir,slp,hur
//   &time%3E%3Dnow-6hours&atmp%3E-90&atmp%3C60
// Units verified live from ERDDAP row 1:
//   latitude: degrees_north, longitude: degrees_east, time: UTC ISO-8601,
//   atmp: Deg C (air temperature only, never SST), windspd: m/s,
//   winddir: Deg true, slp: hPa, hur: % (0-100).
// Note: NOAA CO-OPS coastal met stations (VCAT2, PTBM6, BZBM3, BATN6, ...)
// are included directly in this single bulk ERDDAP table (CO-OPS's own API
// requires 1 HTTP call per station, so OSMC covers them cleanly in bulk).

class NoaaOsmcOceanProvider final : public IStationProvider {
  public:
    std::string name() const override { return "NOAA OSMC Oceans"; }
    GeoBounds bounds() const override { return {-90.0, 90.0, -180.0, 180.0}; }
    bool isGlobal() const override { return true; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::Wind | VarMask::Pressure |
               VarMask::Humidity;
    }
    ProviderTier providerTier() const override {
        return ProviderTier::StartupBackbone;
    }
    QualityTier qualityTier() const override {
        return QualityTier::OfficialNMHS;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        const std::string url =
            "https://osmc.noaa.gov/erddap/tabledap/OSMC_30day.csv?"
            "platform_code,latitude,longitude,time,atmp,windspd,winddir,slp,hur"
            "&time%3E%3Dnow-6hours&atmp%3E-90&atmp%3C60";
        const std::string cachePath =
            (fs::path(cacheDir) / "providers" / "noaa_osmc_oceans.csv")
                .string();

        std::string body;
        if (!http_utils::httpGetCached(url, cachePath, kObsCacheTtlSec, body,
                                       35L)) {
            return false;
        }

        std::unordered_map<std::string, StationObs> latestByPlatform;
        latestByPlatform.reserve(2048);

        size_t pos = 0;
        int lineNum = 0;
        while (pos < body.size()) {
            size_t end = body.find('\n', pos);
            if (end == std::string::npos) end = body.size();
            std::string_view line(body.data() + pos, end - pos);
            if (!line.empty() && line.back() == '\r') line.remove_suffix(1);
            pos = (end < body.size()) ? end + 1 : body.size();

            ++lineNum;
            if (lineNum <= 2 || line.empty()) continue; // skip header + units

            const auto cols = splitView(line, ',');
            if (cols.size() < 9) continue;

            const std::string plat = trim(cols[0]);
            if (plat.empty()) continue;

            double lat = 0.0, lon = 0.0;
            if (!parseDoubleStrict(cols[1], lat) ||
                !parseDoubleStrict(cols[2], lon)) {
                continue;
            }
            if (!validLatLon(lat, lon)) continue;

            const int64_t ts = parseIsoUtc(cols[3]);
            if (ts <= 0) continue;

            StationObs obs;
            obs.stationId = "OSMC:" + plat;
            obs.latDeg = lat;
            obs.lonDeg = lon;
            obs.elevationM = 0.0;
            obs.hasElevation = true;
            obs.timestampSec = ts;
            obs.qualityTier = QualityTier::OfficialNMHS;

            double val = 0.0;
            if (parseDoubleStrict(cols[4], val) && val >= -85.0 &&
                val <= 60.0) {
                obs.tempC = val;
            }
            if (parseDoubleStrict(cols[5], val) && val >= 0.0 &&
                val <= 120.0) {
                obs.windSpeedMs = val;
            }
            if (parseDoubleStrict(cols[6], val) && val >= 0.0 &&
                val <= 360.0) {
                obs.windDirDeg = val;
            }
            if (parseDoubleStrict(cols[7], val) && val >= 850.0 &&
                val <= 1085.0) {
                obs.pressureHpa = val;
                obs.pressureRef = 1; // PressureRef::Mslp
            }
            if (parseDoubleStrict(cols[8], val) && val >= 0.0 &&
                val <= 100.0) {
                obs.humidityPct = val;
            }

            if (!obs.tempC && !obs.windSpeedMs && !obs.pressureHpa &&
                !obs.humidityPct) {
                continue;
            }

            auto it = latestByPlatform.find(plat);
            if (it == latestByPlatform.end()) {
                latestByPlatform.emplace(plat, std::move(obs));
            } else if (obs.timestampSec > it->second.timestampSec) {
                // Keep newest timestamp; preserve recent auxiliary vars if
                // newest row omitted them within 60 min.
                const int64_t dt = obs.timestampSec - it->second.timestampSec;
                if (dt <= 3600) {
                    if (!obs.windSpeedMs && it->second.windSpeedMs) {
                        obs.windSpeedMs = it->second.windSpeedMs;
                        obs.windDirDeg = it->second.windDirDeg;
                    }
                    if (!obs.pressureHpa && it->second.pressureHpa) {
                        obs.pressureHpa = it->second.pressureHpa;
                    }
                    if (!obs.humidityPct && it->second.humidityPct) {
                        obs.humidityPct = it->second.humidityPct;
                    }
                }
                it->second = std::move(obs);
            } else if (obs.timestampSec == it->second.timestampSec) {
                if (!it->second.tempC && obs.tempC) it->second.tempC = obs.tempC;
                if (!it->second.windSpeedMs && obs.windSpeedMs) {
                    it->second.windSpeedMs = obs.windSpeedMs;
                    it->second.windDirDeg = obs.windDirDeg;
                }
                if (!it->second.pressureHpa && obs.pressureHpa) {
                    it->second.pressureHpa = obs.pressureHpa;
                }
                if (!it->second.humidityPct && obs.humidityPct) {
                    it->second.humidityPct = obs.humidityPct;
                }
            }
        }

        out.reserve(out.size() + latestByPlatform.size());
        for (auto &kv : latestByPlatform) {
            out.push_back(std::move(kv.second));
        }
        return !latestByPlatform.empty();
    }
};

// ============================================================================
// 2. Irish Marine Institute Weather Buoy Network (IWBNetwork ERDDAP)
// ============================================================================
// Endpoint verified live:
//   https://erddap.marine.ie/erddap/tabledap/IWBNetwork.csv?
//   station_id,latitude,longitude,time,AirTemperature,WindSpeed,WindDirection,
//   AtmosphericPressure,RelativeHumidity&time%3E%3Dnow-6hours
// Units verified live from ERDDAP row 1:
//   AirTemperature: degrees_C, WindSpeed: knots (* 0.514444 -> m/s),
//   WindDirection: degrees true, AtmosphericPressure: millibars (= hPa),
//   RelativeHumidity: percent.

class IrishMarineBuoyProvider final : public IStationProvider {
  public:
    std::string name() const override { return "Irish Marine IWB"; }
    GeoBounds bounds() const override { return {48.0, 57.5, -17.0, -3.0}; }
    bool isGlobal() const override { return false; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::Wind | VarMask::Pressure |
               VarMask::Humidity;
    }
    ProviderTier providerTier() const override {
        return ProviderTier::RegionalLazy;
    }
    QualityTier qualityTier() const override {
        return QualityTier::OfficialNMHS;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        const std::string url =
            "https://erddap.marine.ie/erddap/tabledap/IWBNetwork.csv?"
            "station_id,latitude,longitude,time,AirTemperature,WindSpeed,"
            "WindDirection,AtmosphericPressure,RelativeHumidity"
            "&time%3E%3Dnow-6hours";
        const std::string cachePath =
            (fs::path(cacheDir) / "providers" / "irish_marine_iwb.csv")
                .string();

        std::string body;
        if (!http_utils::httpGetCached(url, cachePath, kObsCacheTtlSec, body,
                                       15L)) {
            return false;
        }

        std::unordered_map<std::string, StationObs> latestByStation;
        size_t pos = 0;
        int lineNum = 0;
        while (pos < body.size()) {
            size_t end = body.find('\n', pos);
            if (end == std::string::npos) end = body.size();
            std::string_view line(body.data() + pos, end - pos);
            if (!line.empty() && line.back() == '\r') line.remove_suffix(1);
            pos = (end < body.size()) ? end + 1 : body.size();

            ++lineNum;
            if (lineNum <= 2 || line.empty()) continue;

            const auto cols = splitView(line, ',');
            if (cols.size() < 9) continue;

            const std::string stId = trim(cols[0]);
            if (stId.empty()) continue;

            double lat = 0.0, lon = 0.0;
            if (!parseDoubleStrict(cols[1], lat) ||
                !parseDoubleStrict(cols[2], lon)) {
                continue;
            }
            if (!validLatLon(lat, lon)) continue;

            const int64_t ts = parseIsoUtc(cols[3]);
            if (ts <= 0) continue;

            StationObs obs;
            obs.stationId = "IWB:" + stId;
            obs.latDeg = lat;
            obs.lonDeg = lon;
            obs.elevationM = 0.0;
            obs.hasElevation = true;
            obs.timestampSec = ts;
            obs.qualityTier = QualityTier::OfficialNMHS;

            double val = 0.0;
            if (parseDoubleStrict(cols[4], val) && val >= -40.0 &&
                val <= 50.0) {
                obs.tempC = val;
            }
            if (parseDoubleStrict(cols[5], val) && val >= 0.0 &&
                val <= 200.0) {
                obs.windSpeedMs = val * kKnotsToMs;
            }
            if (parseDoubleStrict(cols[6], val) && val >= 0.0 &&
                val <= 360.0) {
                obs.windDirDeg = val;
            }
            if (parseDoubleStrict(cols[7], val) && val >= 850.0 &&
                val <= 1085.0) {
                obs.pressureHpa = val;
                obs.pressureRef = 1; // PressureRef::Mslp
            }
            if (parseDoubleStrict(cols[8], val) && val >= 0.0 &&
                val <= 100.0) {
                obs.humidityPct = val;
            }

            if (!obs.tempC && !obs.windSpeedMs && !obs.pressureHpa &&
                !obs.humidityPct) {
                continue;
            }

            auto it = latestByStation.find(stId);
            if (it == latestByStation.end() ||
                obs.timestampSec >= it->second.timestampSec) {
                latestByStation[stId] = std::move(obs);
            }
        }

        out.reserve(out.size() + latestByStation.size());
        for (auto &kv : latestByStation) {
            out.push_back(std::move(kv.second));
        }
        return !latestByStation.empty();
    }
};

// ============================================================================
// 3. CWOP / APRS-IS Anonymous Weather + Solar Stream
// ============================================================================
// Connects read-only (`user EMETEO pass -1 vers EarthMeteo 0.2 filter t/w`)
// via non-blocking POSIX TCP socket for at most 4.0 seconds (disk-cached
// 15 min). Primary server: firenet.aprs2.net:14580 (aggregates CWOP + APRS-IS
// weather & solar packets at ~30-55 packets/s); falls back to
// cwop.aprs.net:14580 and rotate.aprs2.net:14580.

bool isAsciiDigit(char c) {
    return c >= '0' && c <= '9';
}

bool parseFixedUint(std::string_view sv, int &out) {
    if (sv.empty()) return false;
    int v = 0;
    for (char c : sv) {
        if (!isAsciiDigit(c)) return false;
        v = v * 10 + (c - '0');
    }
    out = v;
    return true;
}

bool parseFixedSignedInt(std::string_view sv, int &out) {
    if (sv.empty()) return false;
    size_t i = 0;
    bool neg = false;
    if (sv[0] == '-') {
        neg = true;
        i = 1;
        if (i >= sv.size()) return false;
    }
    int v = 0;
    for (; i < sv.size(); ++i) {
        if (!isAsciiDigit(sv[i])) return false;
        v = v * 10 + (sv[i] - '0');
    }
    out = neg ? -v : v;
    return true;
}

// Parses uncompressed APRS lat "DDMM.MM[N|S]" (8 chars) -> decimal degrees.
bool parseAprsLat(std::string_view sv, double &outLat) {
    if (sv.size() < 8) return false;
    if (sv[4] != '.') return false;
    const char hemi = sv[7];
    if (hemi != 'N' && hemi != 'S') return false;
    int deg = 0, minInt = 0, minFrac = 0;
    if (!parseFixedUint(sv.substr(0, 2), deg) ||
        !parseFixedUint(sv.substr(2, 2), minInt) ||
        !parseFixedUint(sv.substr(5, 2), minFrac)) {
        return false;
    }
    if (deg > 90 || minInt >= 60) return false;
    double lat = static_cast<double>(deg) +
                 (static_cast<double>(minInt) +
                  static_cast<double>(minFrac) * 0.01) /
                     60.0;
    if (hemi == 'S') lat = -lat;
    if (lat < -90.0 || lat > 90.0) return false;
    outLat = lat;
    return true;
}

// Parses uncompressed APRS lon "DDDMM.MM[E|W]" (9 chars) -> decimal degrees.
bool parseAprsLon(std::string_view sv, double &outLon) {
    if (sv.size() < 9) return false;
    if (sv[5] != '.') return false;
    const char hemi = sv[8];
    if (hemi != 'E' && hemi != 'W') return false;
    int deg = 0, minInt = 0, minFrac = 0;
    if (!parseFixedUint(sv.substr(0, 3), deg) ||
        !parseFixedUint(sv.substr(3, 2), minInt) ||
        !parseFixedUint(sv.substr(6, 2), minFrac)) {
        return false;
    }
    if (deg > 180 || minInt >= 60) return false;
    double lon = static_cast<double>(deg) +
                 (static_cast<double>(minInt) +
                  static_cast<double>(minFrac) * 0.01) /
                     60.0;
    if (hemi == 'W') lon = -lon;
    if (lon < -180.0 || lon > 180.0) return false;
    outLon = lon;
    return true;
}

bool parseAprsWeatherLine(std::string_view line, int64_t nowUtc,
                          StationObs &out) {
    if (line.empty() || line[0] == '#') return false;
    const size_t gt = line.find('>');
    const size_t colon = line.find(':');
    if (gt == std::string_view::npos || colon == std::string_view::npos ||
        gt == 0 || colon <= gt + 1 || colon + 2 >= line.size()) {
        return false;
    }

    std::string stId = trim(line.substr(0, gt));
    const std::string_view payload = line.substr(colon + 1);
    const char ptype = payload[0];

    size_t posOffset = 0;
    if (ptype == '!' || ptype == '=') {
        posOffset = 1;
    } else if (ptype == '/' || ptype == '@') {
        // 7-char timestamp (DDHHMMz / HHMMSSh / DDHHMM/) precedes position.
        posOffset = 8;
    } else if (ptype == ';') {
        // Object report: ';' + 9-char name + '*' (live) + 7-char timestamp.
        if (payload.size() < 18 + 19) return false;
        if (payload[10] != '*') return false; // skip killed ('_') objects
        const std::string objName = trim(payload.substr(1, 9));
        if (!objName.empty()) stId = objName;
        posOffset = 18;
    } else {
        return false;
    }

    if (stId.empty() || payload.size() < posOffset + 19) return false;

    // Uncompressed position: 8-char lat + 1-char symTable + 9-char lon + 1-char symCode
    double lat = 0.0, lon = 0.0;
    if (!parseAprsLat(payload.substr(posOffset, 8), lat)) return false;
    if (!parseAprsLon(payload.substr(posOffset + 9, 9), lon)) return false;
    if (payload[posOffset + 18] != '_') return false; // '_' = weather station
    if (!validLatLon(lat, lon)) return false;

    std::string_view wx = payload.substr(posOffset + 19);
    if (wx.empty()) return false;

    StationObs obs;
    obs.stationId = "CWOP:" + stId;
    obs.latDeg = lat;
    obs.lonDeg = lon;
    obs.elevationM = 0.0;
    obs.timestampSec = nowUtc;
    obs.qualityTier = QualityTier::CitizenIoT;

    size_t i = 0;
    // Optional leading wind direction/speed: "ccc/sss" (7 chars)
    if (wx.size() >= 7 && wx[3] == '/') {
        int dir = 0, spdMph = 0;
        if (parseFixedUint(wx.substr(0, 3), dir) && dir >= 0 && dir <= 360) {
            obs.windDirDeg = static_cast<double>(dir);
        }
        if (parseFixedUint(wx.substr(4, 3), spdMph) && spdMph >= 0 &&
            spdMph <= 250) {
            obs.windSpeedMs = static_cast<double>(spdMph) * kMphToMs;
        }
        i = 7;
    }

    // Parse contiguous APRS weather telemetry tokens; stop at comment text
    // so free-text software tags (e.g. "AmbientCWOP.com", "Kollerschlag")
    // can never be misread as L/l solar or other fields.
    while (i < wx.size()) {
        const char tag = wx[i];
        if (tag == 'c' && i + 4 <= wx.size()) {
            int dir = 0;
            if (!obs.windDirDeg && parseFixedUint(wx.substr(i + 1, 3), dir) &&
                dir >= 0 && dir <= 360) {
                obs.windDirDeg = static_cast<double>(dir);
            }
            i += 4;
        } else if (tag == 's' && i + 4 <= wx.size()) {
            int spdMph = 0;
            if (!obs.windSpeedMs &&
                parseFixedUint(wx.substr(i + 1, 3), spdMph) && spdMph >= 0 &&
                spdMph <= 250) {
                obs.windSpeedMs = static_cast<double>(spdMph) * kMphToMs;
            }
            i += 4;
        } else if (tag == 'g' && i + 4 <= wx.size()) {
            // Gust (mph) - advance past 3-char value or "..."
            i += 4;
        } else if (tag == 't' && i + 4 <= wx.size()) {
            int tempF = 0;
            if (parseFixedSignedInt(wx.substr(i + 1, 3), tempF)) {
                const double tempC =
                    (static_cast<double>(tempF) - 32.0) * (5.0 / 9.0);
                if (tempC >= -60.0 && tempC <= 65.0) {
                    obs.tempC = tempC;
                }
            }
            i += 4;
        } else if (tag == 'r' && i + 4 <= wx.size()) {
            int rain1h = 0;
            if (parseFixedUint(wx.substr(i + 1, 3), rain1h) && rain1h >= 0 &&
                rain1h <= 999) {
                obs.precipMmH =
                    static_cast<double>(rain1h) * kHundredthInchToMm;
            }
            i += 4;
        } else if ((tag == 'p' || tag == 'P') && i + 4 <= wx.size()) {
            // 24h / since-midnight rain - advance
            i += 4;
        } else if (tag == 'h' && i + 3 <= wx.size()) {
            int rh = 0;
            if (parseFixedUint(wx.substr(i + 1, 2), rh)) {
                // APRS spec: h00 denotes 100% relative humidity.
                obs.humidityPct = (rh == 0) ? 100.0 : static_cast<double>(rh);
            }
            i += 3;
        } else if (tag == 'b' && i + 6 <= wx.size()) {
            int baroTenths = 0;
            if (parseFixedUint(wx.substr(i + 1, 5), baroTenths)) {
                const double hpa = static_cast<double>(baroTenths) * 0.1;
                if (hpa >= 850.0 && hpa <= 1085.0) {
                    obs.pressureHpa = hpa;
                    obs.pressureRef = 1; // PressureRef::Mslp
                }
            }
            i += 6;
        } else if ((tag == 'L' || tag == 'l') && i + 4 <= wx.size()) {
            int sol = 0;
            if (parseFixedUint(wx.substr(i + 1, 3), sol)) {
                const double rawWm2 =
                    (tag == 'L') ? static_cast<double>(sol)
                                 : (1000.0 + static_cast<double>(sol));
                double normWm2 = 0.0;
                int64_t midTs = nowUtc;
                if (normalizeSolarWm2(rawWm2, SolarUnit::Wm2, 0, nowUtc,
                                      normWm2, midTs)) {
                    obs.solarWm2 = normWm2;
                    obs.solarTimestampSec = midTs;
                }
            }
            i += 4;
        } else {
            break; // end of weather telemetry block
        }
    }

    if (!obs.tempC && !obs.windSpeedMs && !obs.solarWm2 && !obs.humidityPct &&
        !obs.pressureHpa && !obs.precipMmH) {
        return false;
    }
    out = std::move(obs);
    return true;
}

class CwopAprsIsProvider final : public IStationProvider {
  public:
    ~CwopAprsIsProvider() override {
        stop_.store(true, std::memory_order_release);
        if (listener_.joinable()) {
            listener_.join();
        }
        saveRolling();
    }

    std::string name() const override { return "CWOP/APRS-IS"; }
    GeoBounds bounds() const override { return {-90.0, 90.0, -180.0, 180.0}; }
    bool isGlobal() const override { return true; }
    VarMask supportedVars() const override {
        return VarMask::Temp | VarMask::SolarGhi | VarMask::Wind |
               VarMask::Humidity | VarMask::Pressure | VarMask::Precip;
    }
    ProviderTier providerTier() const override {
        return ProviderTier::StartupBackbone;
    }
    QualityTier qualityTier() const override {
        return QualityTier::CitizenIoT;
    }

    bool fetchLatest(const std::string &cacheDir,
                     std::vector<StationObs> &out) override {
        {
            std::lock_guard<std::mutex> lock(mapMutex_);
            if (rollingPath_.empty()) {
                rollingPath_ =
                    (fs::path(cacheDir) / "providers" / "cwop_rolling.tsv")
                        .string();
                loadRollingLocked();
            }
            if (!started_) {
                started_ = true;
                stop_.store(false, std::memory_order_release);
                listener_ =
                    std::thread(&CwopAprsIsProvider::listenerLoop, this);
            }
        }

        // On cold start with empty cache, wait briefly (up to 2.5s) for initial packets
        for (int i = 0; i < 25; ++i) {
            {
                std::lock_guard<std::mutex> lock(mapMutex_);
                if (!rolling_.empty()) break;
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(100));
        }

        const int64_t nowUtc = static_cast<int64_t>(std::time(nullptr));
        std::lock_guard<std::mutex> lock(mapMutex_);
        out.reserve(out.size() + rolling_.size());
        for (auto it = rolling_.begin(); it != rolling_.end();) {
            if (nowUtc - it->second.timestampSec > 1800) {
                it = rolling_.erase(it);
            } else {
                out.push_back(it->second);
                ++it;
            }
        }
        return !out.empty();
    }

  private:
    void loadRollingLocked() {
        std::string raw;
        if (rollingPath_.empty() || !http_utils::readFileString(rollingPath_, raw))
            return;
        const int64_t nowUtc = static_cast<int64_t>(std::time(nullptr));
        std::istringstream iss(raw);
        std::string line;
        while (std::getline(iss, line)) {
            if (line.empty()) continue;
            std::istringstream ls(line);
            std::string sid;
            double lat = 0.0, lon = 0.0;
            int64_t ts = 0;
            double tC = -999.0, wMs = -999.0, sol = -999.0;
            if (std::getline(ls, sid, '\t') &&
                (ls >> lat >> lon >> ts >> tC >> wMs >> sol)) {
                if (nowUtc - ts > 1800) continue;
                StationObs obs;
                obs.stationId = std::move(sid);
                obs.latDeg = lat;
                obs.lonDeg = lon;
                obs.timestampSec = ts;
                obs.qualityTier = QualityTier::CitizenIoT;
                if (tC > -90.0) obs.tempC = tC;
                if (wMs >= 0.0) obs.windSpeedMs = wMs;
                if (sol >= 0.0) obs.solarWm2 = sol;
                double wDir = -999.0, rh = -999.0, pres = -999.0, prec = -999.0;
                if (ls >> wDir >> rh >> pres >> prec) {
                    if (wDir >= 0.0 && wDir <= 360.0) obs.windDirDeg = wDir;
                    if (rh >= 0.0 && rh <= 100.0) obs.humidityPct = rh;
                    if (pres >= 850.0 && pres <= 1085.0) {
                        obs.pressureHpa = pres;
                        obs.pressureRef = 1; // PressureRef::Mslp
                    }
                    if (prec >= 0.0) obs.precipMmH = prec;
                }
                rolling_[obs.stationId] = std::move(obs);
            }
        }
    }

    void saveRolling() {
        std::string path;
        std::ostringstream oss;
        const int64_t nowUtc = static_cast<int64_t>(std::time(nullptr));
        {
            std::lock_guard<std::mutex> lock(mapMutex_);
            if (rollingPath_.empty() || rolling_.empty()) return;
            path = rollingPath_;
            for (const auto &kv : rolling_) {
                if (nowUtc - kv.second.timestampSec > 1800) continue;
                oss << kv.second.stationId << '\t' << kv.second.latDeg << '\t'
                    << kv.second.lonDeg << '\t' << kv.second.timestampSec
                    << '\t' << kv.second.tempC.value_or(-999.0) << '\t'
                    << kv.second.windSpeedMs.value_or(-999.0) << '\t'
                    << kv.second.solarWm2.value_or(-999.0) << '\t'
                    << kv.second.windDirDeg.value_or(-999.0) << '\t'
                    << kv.second.humidityPct.value_or(-999.0) << '\t'
                    << kv.second.pressureHpa.value_or(-999.0) << '\t'
                    << kv.second.precipMmH.value_or(-999.0) << '\n';
            }
        }
        std::error_code ec;
        fs::create_directories(fs::path(path).parent_path(), ec);
        http_utils::writeFileStringAtomic(path, oss.str());
    }

    void listenerLoop() {
        static constexpr const char *kServers[] = {
            "firenet.aprs2.net",
            "cwop.aprs.net",
            "rotate.aprs2.net",
        };
        size_t srvIdx = 0;
        auto lastSave = std::chrono::steady_clock::now();

        while (!stop_.load(std::memory_order_acquire) &&
               !http_utils::isShuttingDown()) {
            const char *host = kServers[srvIdx % 3];
            ++srvIdx;

            addrinfo hints{};
            hints.ai_family = AF_UNSPEC;
            hints.ai_socktype = SOCK_STREAM;
            addrinfo *res = nullptr;
            if (getaddrinfo(host, "14580", &hints, &res) != 0 || !res) {
                for (int i = 0; i < 20 && !stop_.load(std::memory_order_acquire) &&
                                !http_utils::isShuttingDown();
                     ++i)
                    std::this_thread::sleep_for(std::chrono::milliseconds(250));
                continue;
            }

            int fd = -1;
            for (addrinfo *p = res; p; p = p->ai_next) {
                if (stop_.load(std::memory_order_acquire) ||
                    http_utils::isShuttingDown()) {
                    break;
                }
                fd = socket(p->ai_family, p->ai_socktype, p->ai_protocol);
                if (fd < 0) continue;
                const int fl = fcntl(fd, F_GETFL, 0);
                if (fl >= 0) fcntl(fd, F_SETFL, fl | O_NONBLOCK);
                int crc = connect(fd, p->ai_addr, p->ai_addrlen);
                if (crc == 0) break;
                if (errno == EINPROGRESS) {
                    bool connected = false;
                    for (int t = 0; t < 25 && !stop_.load(std::memory_order_acquire) &&
                                    !http_utils::isShuttingDown();
                         ++t) {
                        struct pollfd pfd{};
                        pfd.fd = fd;
                        pfd.events = POLLOUT;
                        const int pr = poll(&pfd, 1, 200);
                        if (pr > 0) {
                            int soErr = 0;
                            socklen_t len = sizeof(soErr);
                            if (getsockopt(fd, SOL_SOCKET, SO_ERROR, &soErr, &len) == 0 &&
                                soErr == 0) {
                                connected = true;
                            }
                            break;
                        }
                        if (pr < 0 && errno != EINTR) break;
                    }
                    if (connected) break;
                }
                close(fd);
                fd = -1;
            }
            freeaddrinfo(res);

            if (fd < 0) {
                for (int i = 0; i < 20 && !stop_.load(std::memory_order_acquire) &&
                                !http_utils::isShuttingDown();
                     ++i)
                    std::this_thread::sleep_for(std::chrono::milliseconds(250));
                continue;
            }

            const char *login =
                "user N0CALL pass -1 vers EarthMeteo 0.2 filter t/w\r\n";
            send(fd, login, std::strlen(login), 0);

            constexpr size_t kMaxLineBufBytes = 65536;
            constexpr int64_t kMaxRollingAgeSec = 3600;
            std::string buf;
            char chunk[4096];
            while (!stop_.load(std::memory_order_acquire) &&
                   !http_utils::isShuttingDown()) {
                struct pollfd pfd{};
                pfd.fd = fd;
                pfd.events = POLLIN;
                const int sel = poll(&pfd, 1, 250);
                if (sel < 0) {
                    if (errno == EINTR) continue;
                    break;
                }
                if (sel > 0) {
                    if (pfd.revents & (POLLERR | POLLHUP | POLLNVAL)) break;
                    const ssize_t n = recv(fd, chunk, sizeof(chunk), 0);
                    if (n <= 0) break;
                    if (buf.size() + static_cast<size_t>(n) > kMaxLineBufBytes) {
                        buf.clear(); // Drop overlong unterminated line
                    } else {
                        buf.append(chunk, static_cast<size_t>(n));
                    }
                    const int64_t nowUtc = static_cast<int64_t>(std::time(nullptr));
                    size_t nl = 0;
                    while ((nl = buf.find('\n')) != std::string::npos) {
                        std::string_view line(buf.data(), nl);
                        if (!line.empty() && line.back() == '\r')
                            line.remove_suffix(1);
                        StationObs obs;
                        if (parseAprsWeatherLine(line, nowUtc, obs)) {
                            std::lock_guard<std::mutex> lock(mapMutex_);
                            rolling_[obs.stationId] = std::move(obs);
                        }
                        buf.erase(0, nl + 1);
                    }
                }
                const auto now = std::chrono::steady_clock::now();
                if (std::chrono::duration_cast<std::chrono::seconds>(
                        now - lastSave)
                        .count() >= 60) {
                    lastSave = now;
                    const int64_t cutoff =
                        static_cast<int64_t>(std::time(nullptr)) - kMaxRollingAgeSec;
                    {
                        std::lock_guard<std::mutex> lock(mapMutex_);
                        for (auto it = rolling_.begin(); it != rolling_.end();) {
                            if (it->second.timestampSec < cutoff) {
                                it = rolling_.erase(it);
                            } else {
                                ++it;
                            }
                        }
                    }
                    saveRolling();
                }
            }
            close(fd);
        }
    }

    std::mutex mapMutex_;
    std::unordered_map<std::string, StationObs> rolling_;
    std::string rollingPath_;
    bool started_{false};
    std::atomic<bool> stop_{false};
    std::thread listener_;
};

} // namespace

void registerOceanAndCwopProviders(StationProviderPool &pool) {
    pool.addProvider(std::make_shared<NoaaOsmcOceanProvider>());
    pool.addProvider(std::make_shared<IrishMarineBuoyProvider>());
    pool.addProvider(std::make_shared<CwopAprsIsProvider>());
}
