#include "dynamical_baseline.hpp"

#include "http_utils.hpp"
#include "humidity_baseline.hpp"
#include "mini_json.hpp"
#include "pressure_baseline.hpp"
#include "wind_baseline.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <filesystem>
#include <unordered_map>

namespace {

int64_t daysFromCivil(int y, unsigned m, unsigned d) {
    y -= m <= 2;
    const int era = (y >= 0 ? y : y - 399) / 400;
    const unsigned yoe = static_cast<unsigned>(y - era * 400);
    const unsigned doy = (153 * (m + (m > 2 ? -3 : 9)) + 2) / 5 + d - 1;
    const unsigned doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    return static_cast<int64_t>(era) * 146097 + static_cast<int64_t>(doe) -
           719468;
}

int64_t nowEpochSec() {
    return std::chrono::duration_cast<std::chrono::seconds>(
               std::chrono::system_clock::now().time_since_epoch())
        .count();
}

std::string trimAscii(const std::string &s) {
    size_t b = 0;
    while (b < s.size() &&
           (s[b] == ' ' || s[b] == '\t' || s[b] == '\r' || s[b] == '\n')) {
        ++b;
    }
    size_t e = s.size();
    while (e > b && (s[e - 1] == ' ' || s[e - 1] == '\t' || s[e - 1] == '\r' ||
                     s[e - 1] == '\n')) {
        --e;
    }
    return s.substr(b, e - b);
}

std::vector<std::string> splitCsvLine(const std::string &line) {
    std::vector<std::string> cols;
    size_t start = 0;
    while (start <= line.size()) {
        const size_t comma = line.find(',', start);
        if (comma == std::string::npos) {
            cols.push_back(trimAscii(line.substr(start)));
            break;
        }
        cols.push_back(trimAscii(line.substr(start, comma - start)));
        start = comma + 1;
    }
    return cols;
}

bool parseFiniteDouble(const std::string &s, double &out) {
    if (s.empty()) return false;
    char *endPtr = nullptr;
    const double v = std::strtod(s.c_str(), &endPtr);
    if (endPtr == s.c_str() || !std::isfinite(v)) return false;
    out = v;
    return true;
}

double wrapLon180(double lonDeg) {
    double l = std::fmod(lonDeg + 180.0, 360.0);
    if (l < 0.0) l += 360.0;
    return l - 180.0;
}

} // namespace

const char *dynamicalSourceName(DynamicalSource src) {
    switch (src) {
    case DynamicalSource::BrightSky:
        return "BrightSky";
    case DynamicalSource::NoaaGfs:
        return "NOAA_GFS";
    case DynamicalSource::NasaPower:
        return "NASA_POWER";
    case DynamicalSource::None:
    default:
        return "None";
    }
}

DynamicalBaseline::DynamicalBaseline(std::string cacheDir, int maxDistMeters)
    : cacheDir_(std::move(cacheDir)), maxDistMeters_(maxDistMeters) {}

DynamicalBaseline::~DynamicalBaseline() {
    shuttingDown_.store(true, std::memory_order_release);
    std::vector<BgFetchTask> threads;
    {
        std::lock_guard<std::mutex> lock(threadMutex_);
        threads.swap(bgThreads_);
    }
    for (auto &task : threads) {
        if (task.thread.joinable()) task.thread.join();
    }
}

std::string DynamicalBaseline::formatUtcDate(int64_t tsSec) {
    std::time_t tt = static_cast<std::time_t>(tsSec);
    std::tm tmUtc{};
    gmtime_r(&tt, &tmUtc);
    char buf[16];
    std::snprintf(buf, sizeof(buf), "%04d-%02d-%02d", tmUtc.tm_year + 1900,
                  tmUtc.tm_mon + 1, tmUtc.tm_mday);
    return std::string(buf);
}

std::string DynamicalBaseline::formatUtcDateCompact(int64_t tsSec) {
    std::time_t tt = static_cast<std::time_t>(tsSec);
    std::tm tmUtc{};
    gmtime_r(&tt, &tmUtc);
    char buf[16];
    std::snprintf(buf, sizeof(buf), "%04d%02d%02d", tmUtc.tm_year + 1900,
                  tmUtc.tm_mon + 1, tmUtc.tm_mday);
    return std::string(buf);
}

std::string DynamicalBaseline::formatUtcIso(int64_t tsSec) {
    std::time_t tt = static_cast<std::time_t>(tsSec);
    std::tm tmUtc{};
    gmtime_r(&tt, &tmUtc);
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%04d-%02d-%02dT%02d:%02d:%02dZ",
                  tmUtc.tm_year + 1900, tmUtc.tm_mon + 1, tmUtc.tm_mday,
                  tmUtc.tm_hour, tmUtc.tm_min, tmUtc.tm_sec);
    return std::string(buf);
}

int64_t DynamicalBaseline::parseIsoUtcTimestamp(const std::string &iso) {
    if (iso.size() < 19) return -1;
    int y = 0, m = 0, d = 0, hh = 0, mm = 0, ss = 0;
    if (std::sscanf(iso.c_str(), "%d-%d-%dT%d:%d:%d", &y, &m, &d, &hh, &mm,
                    &ss) != 6) {
        return -1;
    }
    if (m < 1 || m > 12 || d < 1 || d > 31) return -1;
    int64_t epoch = daysFromCivil(y, static_cast<unsigned>(m),
                                  static_cast<unsigned>(d)) *
                        86400LL +
                    static_cast<int64_t>(hh) * 3600LL +
                    static_cast<int64_t>(mm) * 60LL +
                    static_cast<int64_t>(ss);
    // Handle trailing timezone offset (+HH:MM or -HH:MM) after index 19.
    if (iso.size() >= 25 && (iso[19] == '+' || iso[19] == '-')) {
        int oh = 0, om = 0;
        if (std::sscanf(iso.c_str() + 20, "%d:%d", &oh, &om) == 2) {
            int64_t offsetSec = static_cast<int64_t>(oh) * 3600LL +
                                static_cast<int64_t>(om) * 60LL;
            if (iso[19] == '+') {
                epoch -= offsetSec;
            } else {
                epoch += offsetSec;
            }
        }
    }
    return epoch;
}

int64_t DynamicalBaseline::parsePowerUtcTimestamp(const std::string &ymdhh) {
    if (ymdhh.size() != 10) return -1;
    int y = 0, m = 0, d = 0, hh = 0;
    if (std::sscanf(ymdhh.c_str(), "%4d%2d%2d%2d", &y, &m, &d, &hh) != 4) {
        return -1;
    }
    if (y < 1970 || y > 2100 || m < 1 || m > 12 || d < 1 || d > 31 || hh < 0 ||
        hh > 23) {
        return -1;
    }
    return daysFromCivil(y, static_cast<unsigned>(m),
                         static_cast<unsigned>(d)) *
               86400LL +
           static_cast<int64_t>(hh) * 3600LL;
}

bool DynamicalBaseline::parseBrightSkyJson(
    const std::string &jsonBody, std::vector<DynamicalSample> &outSeries,
    double *outMinDistKm, int maxDistMeters) {
    outSeries.clear();
    if (outMinDistKm) *outMinDistKm = -1.0;

    mini_json::JsonValue root;
    if (!mini_json::parseJson(jsonBody, root)) return false;

    double minDistKm = -1.0;
    if (const auto *sources = root.field("sources")) {
        if (const auto *arr = sources->asArray()) {
            for (const auto &src : *arr) {
                if (const auto *distVal = src.field("distance")) {
                    if (distVal->isNumber()) {
                        const double km = distVal->asDouble() / 1000.0;
                        if (std::isfinite(km) &&
                            (minDistKm < 0.0 || km < minDistKm)) {
                            minDistKm = km;
                        }
                    }
                }
            }
        }
    }
    if (outMinDistKm) *outMinDistKm = minDistKm;

    if (maxDistMeters > 0 && minDistKm >= 0.0 &&
        minDistKm * 1000.0 > static_cast<double>(maxDistMeters)) {
        return false;
    }

    const auto *weather = root.field("weather");
    if (!weather) return false;
    const auto *arr = weather->asArray();
    if (!arr || arr->empty()) return false;

    outSeries.reserve(arr->size());
    for (const auto &item : *arr) {
        const auto *tsVal = item.field("timestamp");
        if (!tsVal || !tsVal->isString()) continue;
        const int64_t ts = parseIsoUtcTimestamp(tsVal->asString());
        if (ts < 0) continue;

        DynamicalSample s;
        s.timestampSec = ts;
        s.stationDistKm = minDistKm;
        s.source = DynamicalSource::BrightSky;

        if (const auto *v = item.field("temperature")) {
            if (v->isNumber() && std::isfinite(v->asDouble())) {
                s.tempC = v->asDouble();
                s.hasTemp = true;
            }
        }
        if (const auto *v = item.field("dew_point")) {
            if (v->isNumber() && std::isfinite(v->asDouble())) {
                s.dewPointC = v->asDouble();
                s.hasDewPoint = true;
            }
        }
        if (const auto *v = item.field("wind_speed")) {
            if (v->isNumber() && std::isfinite(v->asDouble())) {
                // BrightSky default (units=dwd) returns wind_speed in km/h.
                s.windMs = std::max(0.0, v->asDouble() / 3.6);
                s.hasWind = true;
            }
        }
        if (const auto *v = item.field("pressure_msl")) {
            if (v->isNumber() && std::isfinite(v->asDouble())) {
                s.pressureMslpHpa = v->asDouble();
                s.hasPressure = true;
            }
        }
        if (const auto *v = item.field("precipitation")) {
            if (v->isNumber() && std::isfinite(v->asDouble())) {
                s.precipMmH = std::max(0.0, v->asDouble());
                s.hasPrecip = true;
            }
        }

        s.valid = s.hasTemp || s.hasDewPoint || s.hasWind || s.hasPressure ||
                  s.hasPrecip;
        if (s.valid) {
            outSeries.push_back(s);
        }
    }

    if (outSeries.empty()) return false;

    std::sort(outSeries.begin(), outSeries.end(),
              [](const DynamicalSample &a, const DynamicalSample &b) {
                  return a.timestampSec < b.timestampSec;
              });
    outSeries.erase(
        std::unique(outSeries.begin(), outSeries.end(),
                    [](const DynamicalSample &a, const DynamicalSample &b) {
                        return a.timestampSec == b.timestampSec;
                    }),
        outSeries.end());
    return !outSeries.empty();
}

bool DynamicalBaseline::parseNasaPowerJson(
    const std::string &jsonBody, double latDeg,
    std::vector<DynamicalSample> &outSeries) {
    outSeries.clear();

    mini_json::JsonValue root;
    if (!mini_json::parseJson(jsonBody, root)) return false;

    double gridElevM = 0.0;
    if (const auto *coords = root.atPath("geometry.coordinates")) {
        if (const auto *arr = coords->asArray()) {
            if (arr->size() >= 3 && (*arr)[2].isNumber()) {
                const double z = (*arr)[2].asDouble();
                if (std::isfinite(z) && z >= -500.0 && z <= 9000.0) {
                    gridElevM = z;
                }
            }
        }
    }

    const auto *paramVal = root.atPath("properties.parameter");
    if (!paramVal || !paramVal->isObject()) return false;

    struct PowerAccum {
        DynamicalSample sample;
        double psKpa{0.0};
        bool hasPsKpa{false};
    };
    std::unordered_map<int64_t, PowerAccum> byTs;

    auto ingestParam = [&](const char *key, auto setter) {
        const auto *p = paramVal->field(key);
        if (!p || !p->isObject()) return;
        for (const auto &[tsKey, val] : *p->asObject()) {
            if (!val.isNumber()) continue;
            const double v = val.asDouble();
            // NASA POWER fill_value is -999.0.
            if (!std::isfinite(v) || v <= -990.0) continue;
            const int64_t ts = parsePowerUtcTimestamp(tsKey);
            if (ts < 0) continue;
            auto &acc = byTs[ts];
            acc.sample.timestampSec = ts;
            acc.sample.source = DynamicalSource::NasaPower;
            setter(acc, v);
        }
    };

    ingestParam("T2M", [](PowerAccum &a, double v) {
        if (v >= -110.0 && v <= 70.0) {
            a.sample.tempC = v;
            a.sample.hasTemp = true;
        }
    });
    ingestParam("T2MDEW", [](PowerAccum &a, double v) {
        if (v >= -120.0 && v <= 60.0) {
            a.sample.dewPointC = v;
            a.sample.hasDewPoint = true;
        }
    });
    ingestParam("WS10M", [](PowerAccum &a, double v) {
        if (v >= 0.0 && v <= 150.0) {
            a.sample.windMs = v;
            a.sample.hasWind = true;
        }
    });
    ingestParam("PS", [](PowerAccum &a, double v) {
        if (v >= 30.0 && v <= 115.0) {
            a.psKpa = v;
            a.hasPsKpa = true;
        }
    });
    ingestParam("PRECTOTCORR", [](PowerAccum &a, double v) {
        if (v >= 0.0 && v <= 500.0) {
            a.sample.precipMmH = v;
            a.sample.hasPrecip = true;
        }
    });

    if (byTs.empty()) return false;

    outSeries.reserve(byTs.size());
    for (auto &[ts, acc] : byTs) {
        if (acc.hasPsKpa) {
            const double psHpa = acc.psKpa * 10.0;
            const double tForRed =
                acc.sample.hasTemp ? acc.sample.tempC : 15.0;
            const double mslp = PressureBaseline::stationToMslp(
                psHpa, gridElevM, tForRed, latDeg);
            if (std::isfinite(mslp) && mslp >= PressureBaseline::kMinMslpHpa &&
                mslp <= PressureBaseline::kMaxMslpHpa) {
                acc.sample.pressureMslpHpa = mslp;
                acc.sample.hasPressure = true;
            }
        }
        acc.sample.valid = acc.sample.hasTemp || acc.sample.hasDewPoint ||
                           acc.sample.hasWind || acc.sample.hasPressure ||
                           acc.sample.hasPrecip;
        if (acc.sample.valid) {
            outSeries.push_back(acc.sample);
        }
    }

    if (outSeries.empty()) return false;
    std::sort(outSeries.begin(), outSeries.end(),
              [](const DynamicalSample &a, const DynamicalSample &b) {
                  return a.timestampSec < b.timestampSec;
              });
    return true;
}

bool DynamicalBaseline::parseNoaaGfsCsv(
    const std::string &csvBody, std::vector<DynamicalSample> &outSeries) {
    outSeries.clear();
    if (csvBody.empty()) return false;

    int idxTime = -1;
    int idxTmp2m = -1;
    int idxRh2m = -1;
    int idxU10 = -1;
    int idxV10 = -1;
    int idxPrmsl = -1;
    int idxPrate = -1;

    size_t pos = 0;
    bool gotHeader = false;
    while (pos < csvBody.size()) {
        size_t nl = csvBody.find('\n', pos);
        const std::string line = (nl == std::string::npos)
                                     ? csvBody.substr(pos)
                                     : csvBody.substr(pos, nl - pos);
        pos = (nl == std::string::npos) ? csvBody.size() : (nl + 1);

        const std::string trimmed = trimAscii(line);
        if (trimmed.empty()) continue;

        const auto cols = splitCsvLine(trimmed);
        if (!gotHeader) {
            for (size_t i = 0; i < cols.size(); ++i) {
                const auto &c = cols[i];
                if (c == "time") idxTime = static_cast<int>(i);
                else if (c == "tmp2m") idxTmp2m = static_cast<int>(i);
                else if (c == "rh2m") idxRh2m = static_cast<int>(i);
                else if (c == "ugrd10m") idxU10 = static_cast<int>(i);
                else if (c == "vgrd10m") idxV10 = static_cast<int>(i);
                else if (c == "prmslmsl") idxPrmsl = static_cast<int>(i);
                else if (c == "pratesfc") idxPrate = static_cast<int>(i);
            }
            if (idxTime < 0) return false;
            gotHeader = true;
            continue;
        }

        if (static_cast<size_t>(idxTime) >= cols.size()) continue;
        // Skip ERDDAP units row ("UTC,degrees_north,...") or malformed lines.
        const int64_t ts = parseIsoUtcTimestamp(cols[idxTime]);
        if (ts < 0) continue;

        DynamicalSample s;
        s.timestampSec = ts;
        s.source = DynamicalSource::NoaaGfs;

        double val = 0.0;
        if (idxTmp2m >= 0 && static_cast<size_t>(idxTmp2m) < cols.size() &&
            parseFiniteDouble(cols[idxTmp2m], val)) {
            const double tC = val - 273.15;
            if (tC >= -110.0 && tC <= 70.0) {
                s.tempC = tC;
                s.hasTemp = true;
            }
        }
        if (s.hasTemp && idxRh2m >= 0 &&
            static_cast<size_t>(idxRh2m) < cols.size() &&
            parseFiniteDouble(cols[idxRh2m], val)) {
            if (val >= 0.5 && val <= 105.0) {
                const double td = HumidityBaseline::dewPointFromTempRh(
                    s.tempC, std::clamp(val, 1.0, 100.0));
                if (std::isfinite(td)) {
                    s.dewPointC = td;
                    s.hasDewPoint = true;
                }
            }
        }
        if (idxU10 >= 0 && idxV10 >= 0 &&
            static_cast<size_t>(idxU10) < cols.size() &&
            static_cast<size_t>(idxV10) < cols.size()) {
            double u = 0.0, v = 0.0;
            if (parseFiniteDouble(cols[idxU10], u) &&
                parseFiniteDouble(cols[idxV10], v)) {
                const double spd = std::hypot(u, v);
                if (std::isfinite(spd) && spd <= 150.0) {
                    s.windMs = spd;
                    s.hasWind = true;
                }
            }
        }
        if (idxPrmsl >= 0 && static_cast<size_t>(idxPrmsl) < cols.size() &&
            parseFiniteDouble(cols[idxPrmsl], val)) {
            const double pHpa = val / 100.0;
            if (pHpa >= PressureBaseline::kMinMslpHpa &&
                pHpa <= PressureBaseline::kMaxMslpHpa) {
                s.pressureMslpHpa = pHpa;
                s.hasPressure = true;
            }
        }
        if (idxPrate >= 0 && static_cast<size_t>(idxPrate) < cols.size() &&
            parseFiniteDouble(cols[idxPrate], val)) {
            if (val >= 0.0) {
                s.precipMmH = std::min(500.0, val * 3600.0);
                s.hasPrecip = true;
            }
        }

        s.valid = s.hasTemp || s.hasDewPoint || s.hasWind || s.hasPressure ||
                  s.hasPrecip;
        if (s.valid) {
            outSeries.push_back(s);
        }
    }

    if (outSeries.empty()) return false;

    std::sort(outSeries.begin(), outSeries.end(),
              [](const DynamicalSample &a, const DynamicalSample &b) {
                  return a.timestampSec < b.timestampSec;
              });
    outSeries.erase(
        std::unique(outSeries.begin(), outSeries.end(),
                    [](const DynamicalSample &a, const DynamicalSample &b) {
                        return a.timestampSec == b.timestampSec;
                    }),
        outSeries.end());
    return !outSeries.empty();
}

std::vector<DynamicalSample> DynamicalBaseline::stitchSeries(
    const std::vector<DynamicalSample> &primary,
    const std::vector<DynamicalSample> &fallback,
    int64_t primaryPriorityPadSec) {
    if (primary.empty()) return fallback;
    if (fallback.empty()) return primary;

    std::vector<DynamicalSample> merged = primary;
    merged.reserve(primary.size() + fallback.size());

    for (const auto &f : fallback) {
        if (!f.valid) continue;
        auto it = std::lower_bound(
            primary.begin(), primary.end(), f.timestampSec,
            [](const DynamicalSample &s, int64_t t) {
                return s.timestampSec < t;
            });
        bool coveredByPrimary = false;
        if (it != primary.end() &&
            std::abs(it->timestampSec - f.timestampSec) <=
                primaryPriorityPadSec) {
            coveredByPrimary = true;
        }
        if (!coveredByPrimary && it != primary.begin() &&
            std::abs(f.timestampSec - (it - 1)->timestampSec) <=
                primaryPriorityPadSec) {
            coveredByPrimary = true;
        }
        if (!coveredByPrimary) {
            merged.push_back(f);
        }
    }

    std::sort(merged.begin(), merged.end(),
              [](const DynamicalSample &a, const DynamicalSample &b) {
                  return a.timestampSec < b.timestampSec;
              });
    merged.erase(
        std::unique(merged.begin(), merged.end(),
                    [](const DynamicalSample &a, const DynamicalSample &b) {
                        return a.timestampSec == b.timestampSec;
                    }),
        merged.end());
    return merged;
}

DynamicalSeriesMeans DynamicalBaseline::computeSeriesMeans(
    const std::vector<DynamicalSample> &series) {
    DynamicalSeriesMeans m;
    double sumT = 0.0, sumTd = 0.0, sumW = 0.0, sumP = 0.0, sumR = 0.0;
    size_t nT = 0, nTd = 0, nW = 0, nP = 0, nR = 0;

    for (const auto &s : series) {
        if (!s.valid) continue;
        if (s.hasTemp && std::isfinite(s.tempC)) {
            sumT += s.tempC;
            ++nT;
        }
        if (s.hasDewPoint && std::isfinite(s.dewPointC)) {
            sumTd += s.dewPointC;
            ++nTd;
        }
        if (s.hasWind && std::isfinite(s.windMs)) {
            sumW += std::log(std::max(0.0, s.windMs) +
                             WindBaseline::kLogRatioEpsMs);
            ++nW;
        }
        if (s.hasPressure && std::isfinite(s.pressureMslpHpa)) {
            sumP += s.pressureMslpHpa;
            ++nP;
        }
        if (s.hasPrecip && std::isfinite(s.precipMmH)) {
            sumR += std::log(std::max(0.0, s.precipMmH) + 0.1);
            ++nR;
        }
    }

    if (nT > 0) {
        m.tempC = sumT / static_cast<double>(nT);
        m.hasTemp = true;
    }
    if (nTd > 0) {
        m.dewPointC = sumTd / static_cast<double>(nTd);
        m.hasDewPoint = true;
    }
    if (nW > 0) {
        m.windLogSpeed = sumW / static_cast<double>(nW);
        m.hasWind = true;
    }
    if (nP > 0) {
        m.pressureMslpHpa = sumP / static_cast<double>(nP);
        m.hasPressure = true;
    }
    if (nR > 0) {
        m.precipLogRate = sumR / static_cast<double>(nR);
        m.hasPrecip = true;
    }
    return m;
}

bool DynamicalBaseline::extractSynopticAnomaly(
    const DynamicalSample &sample, const DynamicalSeriesMeans &means,
    DynamicalVar var, double &outAnomaly) {
    if (!sample.valid) return false;
    switch (var) {
    case DynamicalVar::Temperature:
        if (!sample.hasTemp || !means.hasTemp) return false;
        outAnomaly = sample.tempC - means.tempC;
        return std::isfinite(outAnomaly);
    case DynamicalVar::DewPoint:
        if (!sample.hasDewPoint || !means.hasDewPoint) return false;
        outAnomaly = sample.dewPointC - means.dewPointC;
        return std::isfinite(outAnomaly);
    case DynamicalVar::WindLogSpeed:
        if (!sample.hasWind || !means.hasWind) return false;
        outAnomaly =
            std::log(std::max(0.0, sample.windMs) +
                     WindBaseline::kLogRatioEpsMs) -
            means.windLogSpeed;
        return std::isfinite(outAnomaly);
    case DynamicalVar::PressureMslp:
        if (!sample.hasPressure || !means.hasPressure) return false;
        outAnomaly = sample.pressureMslpHpa - means.pressureMslpHpa;
        return std::isfinite(outAnomaly);
    case DynamicalVar::PrecipLogRate:
        if (!sample.hasPrecip || !means.hasPrecip) return false;
        outAnomaly =
            std::log(std::max(0.0, sample.precipMmH) + 0.1) -
            means.precipLogRate;
        return std::isfinite(outAnomaly);
    }
    return false;
}

DynamicalSample DynamicalBaseline::interpolateSeries(
    const std::vector<DynamicalSample> &series, int64_t tsSec,
    int64_t maxGapSec) {
    DynamicalSample out;
    if (series.empty()) return out;

    auto it = std::lower_bound(
        series.begin(), series.end(), tsSec,
        [](const DynamicalSample &s, int64_t t) { return s.timestampSec < t; });

    if (it == series.begin()) {
        if (std::abs(it->timestampSec - tsSec) <= 3600) {
            return *it;
        }
        return out;
    }
    if (it == series.end()) {
        const auto &back = series.back();
        if (std::abs(tsSec - back.timestampSec) <= 3600) {
            return back;
        }
        return out;
    }
    if (it->timestampSec == tsSec) {
        return *it;
    }

    const auto &s1 = *it;
    const auto &s0 = *(it - 1);
    const int64_t dt = s1.timestampSec - s0.timestampSec;
    if (dt <= 0 || dt > maxGapSec) {
        const int64_t d0 = tsSec - s0.timestampSec;
        const int64_t d1 = s1.timestampSec - tsSec;
        if (d0 <= 3600 && d0 <= d1) return s0;
        if (d1 <= 3600) return s1;
        return out;
    }

    const double w =
        static_cast<double>(tsSec - s0.timestampSec) / static_cast<double>(dt);
    auto interpField = [&](bool h0, double v0, bool h1, double v1, bool &outHas,
                           double &outVal) {
        if (h0 && h1) {
            outVal = (1.0 - w) * v0 + w * v1;
            outHas = true;
        } else if (h0 && (tsSec - s0.timestampSec) <= 3600) {
            outVal = v0;
            outHas = true;
        } else if (h1 && (s1.timestampSec - tsSec) <= 3600) {
            outVal = v1;
            outHas = true;
        }
    };

    out.timestampSec = tsSec;
    out.stationDistKm =
        (s0.stationDistKm >= 0.0) ? s0.stationDistKm : s1.stationDistKm;
    out.source = (s0.source != DynamicalSource::None) ? s0.source : s1.source;
    interpField(s0.hasTemp, s0.tempC, s1.hasTemp, s1.tempC, out.hasTemp,
                out.tempC);
    interpField(s0.hasDewPoint, s0.dewPointC, s1.hasDewPoint, s1.dewPointC,
                out.hasDewPoint, out.dewPointC);
    interpField(s0.hasWind, s0.windMs, s1.hasWind, s1.windMs, out.hasWind,
                out.windMs);
    interpField(s0.hasPressure, s0.pressureMslpHpa, s1.hasPressure,
                s1.pressureMslpHpa, out.hasPressure, out.pressureMslpHpa);
    interpField(s0.hasPrecip, s0.precipMmH, s1.hasPrecip, s1.precipMmH,
                out.hasPrecip, out.precipMmH);
    out.valid = out.hasTemp || out.hasDewPoint || out.hasWind ||
                out.hasPressure || out.hasPrecip;
    return out;
}

std::string DynamicalBaseline::buildBrightSkyUrl(
    double latDeg, double lonDeg, const std::string &startDate,
    const std::string &endDate) const {
    char buf[256];
    if (maxDistMeters_ > 0) {
        std::snprintf(
            buf, sizeof(buf),
            "https://api.brightsky.dev/weather?lat=%.4f&lon=%.4f&date=%s&last_date=%s&max_dist=%d",
            latDeg, lonDeg, startDate.c_str(), endDate.c_str(), maxDistMeters_);
    } else {
        std::snprintf(
            buf, sizeof(buf),
            "https://api.brightsky.dev/weather?lat=%.4f&lon=%.4f&date=%s&last_date=%s",
            latDeg, lonDeg, startDate.c_str(), endDate.c_str());
    }
    return std::string(buf);
}

std::string DynamicalBaseline::buildNasaPowerUrl(
    double latDeg, double lonDeg, const std::string &startCompact,
    const std::string &endCompact) {
    char buf[384];
    std::snprintf(
        buf, sizeof(buf),
        "https://power.larc.nasa.gov/api/temporal/hourly/point"
        "?parameters=T2M,T2MDEW,WS10M,PS,PRECTOTCORR&community=RE"
        "&longitude=%.4f&latitude=%.4f&start=%s&end=%s&format=JSON&time-standard=UTC",
        wrapLon180(lonDeg), std::clamp(latDeg, -90.0, 90.0),
        startCompact.c_str(), endCompact.c_str());
    return std::string(buf);
}

std::string DynamicalBaseline::buildNoaaGfsUrl(double latDeg, double lonDeg,
                                               int64_t startUtc,
                                               int64_t endUtc) {
    // Snap requested bounds outward to 3-hourly boundaries for ERDDAP.
    const int64_t t0 = (startUtc / (3 * 3600LL)) * (3 * 3600LL);
    const int64_t t1 = ((endUtc + 3 * 3600LL - 1) / (3 * 3600LL)) * (3 * 3600LL);
    const std::string iso0 = formatUtcIso(t0);
    const std::string iso1 = formatUtcIso(t1);
    const double lat = std::clamp(latDeg, -89.75, 89.75);
    const double lon = std::clamp(wrapLon180(lonDeg), -179.75, 179.75);

    char slice[128];
    std::snprintf(slice, sizeof(slice), "[(%s):1:(%s)][(%.4f)][(%.4f)]",
                  iso0.c_str(), iso1.c_str(), lat, lon);
    const std::string s(slice);
    return "https://pae-paha.pacioos.hawaii.edu/erddap/griddap/"
           "ncep_global_lon180.csv?tmp2m" +
           s + ",rh2m" + s + ",ugrd10m" + s + ",vgrd10m" + s + ",prmslmsl" +
           s + ",pratesfc" + s;
}

std::string DynamicalBaseline::makeBrightSkyKey(
    double latDeg, double lonDeg, const std::string &startDate,
    const std::string &endDate, double gridStepDeg) const {
    const double qLat = std::round(latDeg / gridStepDeg) * gridStepDeg;
    const double qLon = std::round(lonDeg / gridStepDeg) * gridStepDeg;
    char buf[160];
    std::snprintf(buf, sizeof(buf), "bs_%.2f_%.2f_%s_%s_d%d", qLat, qLon,
                  startDate.c_str(), endDate.c_str(), maxDistMeters_);
    return std::string(buf);
}

std::string DynamicalBaseline::makeBrightSkyNegKey(double latDeg,
                                                   double lonDeg) const {
    const double qLat = std::round(latDeg / 0.25) * 0.25;
    const double qLon = std::round(lonDeg / 0.25) * 0.25;
    char buf[128];
    std::snprintf(buf, sizeof(buf), "bs_neg_%.2f_%.2f_d%d", qLat, qLon,
                  maxDistMeters_);
    return std::string(buf);
}

std::string DynamicalBaseline::makePowerKey(double latDeg, double lonDeg,
                                            const std::string &startCompact,
                                            const std::string &endCompact) {
    const double qLat = std::round(latDeg / 0.25) * 0.25;
    const double qLon = std::round(wrapLon180(lonDeg) / 0.25) * 0.25;
    char buf[160];
    std::snprintf(buf, sizeof(buf), "power_%.2f_%.2f_%s_%s", qLat, qLon,
                  startCompact.c_str(), endCompact.c_str());
    return std::string(buf);
}

std::string DynamicalBaseline::makeGfsKey(double latDeg, double lonDeg,
                                          const std::string &startDate,
                                          const std::string &endDate) {
    const double qLat = std::round(latDeg / 0.5) * 0.5;
    const double qLon = std::round(wrapLon180(lonDeg) / 0.5) * 0.5;
    char buf[160];
    std::snprintf(buf, sizeof(buf), "gfs_%.2f_%.2f_%s_%s", qLat, qLon,
                  startDate.c_str(), endDate.c_str());
    return std::string(buf);
}

std::string DynamicalBaseline::buildCachePath(const std::string &key,
                                              const char *ext) const {
    return (std::filesystem::path(cacheDir_) / (key + ext)).string();
}

bool DynamicalBaseline::isBrightSkyKnownNegative(double latDeg,
                                                 double lonDeg) const {
    const std::string negKey = makeBrightSkyNegKey(latDeg, lonDeg);
    {
        std::lock_guard<std::mutex> lock(cacheMutex_);
        auto it = memCache_.find(negKey);
        if (it != memCache_.end() && it->second.negative) return true;
    }
    if (!http_utils::isBypassCache()) {
        const std::string negPath = buildCachePath(negKey, ".json");
        std::error_code ec;
        if (std::filesystem::exists(negPath, ec)) {
            std::string body;
            if (http_utils::readFileString(negPath, body) &&
                body == "{\"negative\":true}") {
                std::lock_guard<std::mutex> lock(cacheMutex_);
                memCache_[negKey] = CachedSeries{{}, {}, true, nowEpochSec()};
                return true;
            }
        }
    }
    return false;
}

void DynamicalBaseline::markBrightSkyNegative(double latDeg,
                                              double lonDeg) const {
    const std::string negKey = makeBrightSkyNegKey(latDeg, lonDeg);
    const std::string negPath = buildCachePath(negKey, ".json");
    http_utils::writeFileStringAtomic(negPath, "{\"negative\":true}");
    std::lock_guard<std::mutex> lock(cacheMutex_);
    memCache_[negKey] = CachedSeries{{}, {}, true, nowEpochSec()};
}

bool DynamicalBaseline::fetchBrightSkySeries(
    double latDeg, double lonDeg, int64_t startUtc, int64_t endUtc,
    double gridStepDeg, std::vector<DynamicalSample> &outSeries) const {
    outSeries.clear();
    if (isBrightSkyKnownNegative(latDeg, lonDeg)) return false;

    const std::string startDate = formatUtcDate(startUtc);
    const std::string endDate = formatUtcDate(endUtc + 86400);
    const std::string key =
        makeBrightSkyKey(latDeg, lonDeg, startDate, endDate, gridStepDeg);
    const std::string cachePath = buildCachePath(key, ".json");

    std::string body;
    if (!http_utils::isBypassCache()) {
        std::error_code ec;
        if (std::filesystem::exists(cachePath, ec) &&
            http_utils::readFileString(cachePath, body) && !body.empty()) {
            if (body == "{\"negative\":true}") return false;
            if (parseBrightSkyJson(body, outSeries, nullptr, maxDistMeters_)) {
                return true;
            }
        }
    }

    const std::string url = buildBrightSkyUrl(latDeg, lonDeg, startDate, endDate);
    long httpCode = 0;
    int retryAfter = 0;
    if (http_utils::httpGetWithStatus(url, body, httpCode, retryAfter, 12L,
                                      true)) {
        if (parseBrightSkyJson(body, outSeries, nullptr, maxDistMeters_)) {
            http_utils::writeFileStringAtomic(cachePath, body);
            return true;
        }
        // Parsed OK or valid response but nearest station exceeded maxDistMeters_.
        markBrightSkyNegative(latDeg, lonDeg);
        return false;
    }
    if (httpCode == 404) {
        markBrightSkyNegative(latDeg, lonDeg);
    }
    return false;
}

bool DynamicalBaseline::fetchNasaPowerSeries(
    double latDeg, double lonDeg, int64_t startUtc, int64_t endUtc,
    std::vector<DynamicalSample> &outSeries) const {
    outSeries.clear();
    if (endUtc < startUtc) return false;

    // NASA POWER hourly point API supports up to ~365 days per request.
    constexpr int64_t kMaxChunkSec = 360LL * 86400LL;
    const int64_t now = nowEpochSec();

    for (int64_t cStart = startUtc; cStart <= endUtc;
         cStart += kMaxChunkSec + 86400LL) {
        const int64_t cEnd = std::min(endUtc, cStart + kMaxChunkSec);
        const std::string sCompact = formatUtcDateCompact(cStart);
        const std::string eCompact = formatUtcDateCompact(cEnd);
        const std::string key = makePowerKey(latDeg, lonDeg, sCompact, eCompact);
        const std::string cachePath = buildCachePath(key, ".json");
        const int ttlSec = (cEnd > now - 7 * 86400LL) ? 6 * 3600 : 30 * 86400;

        std::string body;
        std::vector<DynamicalSample> chunk;
        bool ok = false;
        if (!http_utils::isBypassCache()) {
            std::error_code ec;
            if (std::filesystem::exists(cachePath, ec) &&
                http_utils::readFileString(cachePath, body) && !body.empty()) {
                ok = parseNasaPowerJson(body, latDeg, chunk);
            }
        }
        if (!ok) {
            const std::string url =
                buildNasaPowerUrl(latDeg, lonDeg, sCompact, eCompact);
            if (http_utils::httpGetCached(url, cachePath, ttlSec, body, 25L)) {
                ok = parseNasaPowerJson(body, latDeg, chunk);
            }
        }
        if (ok && !chunk.empty()) {
            outSeries.insert(outSeries.end(), chunk.begin(), chunk.end());
        }
    }

    if (outSeries.empty()) return false;
    std::sort(outSeries.begin(), outSeries.end(),
              [](const DynamicalSample &a, const DynamicalSample &b) {
                  return a.timestampSec < b.timestampSec;
              });
    outSeries.erase(
        std::unique(outSeries.begin(), outSeries.end(),
                    [](const DynamicalSample &a, const DynamicalSample &b) {
                        return a.timestampSec == b.timestampSec;
                    }),
        outSeries.end());
    return !outSeries.empty();
}

bool DynamicalBaseline::fetchNoaaGfsSeries(
    double latDeg, double lonDeg, int64_t startUtc, int64_t endUtc,
    std::vector<DynamicalSample> &outSeries) const {
    outSeries.clear();
    if (endUtc < startUtc) return false;

    const std::string sDate = formatUtcDate(startUtc);
    const std::string eDate = formatUtcDate(endUtc + 86400LL);
    const std::string key = makeGfsKey(latDeg, lonDeg, sDate, eDate);
    const std::string cachePath = buildCachePath(key, ".csv");
    const int64_t now = nowEpochSec();
    const int ttlSec = (endUtc > now - 48 * 3600LL) ? 3600 : 7 * 86400;

    std::string body;
    if (!http_utils::isBypassCache()) {
        std::error_code ec;
        if (std::filesystem::exists(cachePath, ec) &&
            http_utils::readFileString(cachePath, body) && !body.empty()) {
            if (parseNoaaGfsCsv(body, outSeries)) return true;
        }
    }

    const std::string url = buildNoaaGfsUrl(latDeg, lonDeg, startUtc, endUtc);
    if (http_utils::httpGetCached(url, cachePath, ttlSec, body, 15L)) {
        return parseNoaaGfsCsv(body, outSeries);
    }
    return false;
}

bool DynamicalBaseline::fetchHistoricalSeries(
    double latDeg, double lonDeg, int64_t startUtc, int64_t endUtc,
    std::vector<DynamicalSample> &outSeries) const {
    outSeries.clear();
    if (!std::isfinite(latDeg) || !std::isfinite(lonDeg) || endUtc < startUtc) {
        return false;
    }

    const std::string startDate = formatUtcDate(startUtc);
    const std::string endDate = formatUtcDate(endUtc + 86400LL);
    const double qLat = std::round(latDeg / 0.1) * 0.1;
    const double qLon = std::round(wrapLon180(lonDeg) / 0.1) * 0.1;
    char compBuf[160];
    std::snprintf(compBuf, sizeof(compBuf), "hist_%.2f_%.2f_%s_%s_d%d", qLat,
                  qLon, startDate.c_str(), endDate.c_str(), maxDistMeters_);
    const std::string compKey(compBuf);

    {
        std::lock_guard<std::mutex> lock(cacheMutex_);
        auto it = memCache_.find(compKey);
        if (it != memCache_.end()) {
            if (it->second.negative) return false;
            outSeries = it->second.series;
            return !outSeries.empty();
        }
    }

    const int64_t now = nowEpochSec();

    // Priority 1: DWD BrightSky (< maxDistMeters_, default 50 km).
    std::vector<DynamicalSample> bsSeries;
    if (fetchBrightSkySeries(latDeg, lonDeg, startUtc, endUtc, 0.01,
                             bsSeries) &&
        !bsSeries.empty()) {
        outSeries = std::move(bsSeries);
        std::lock_guard<std::mutex> lock(cacheMutex_);
        memCache_[compKey] =
            CachedSeries{outSeries, computeSeriesMeans(outSeries), false, now};
        return true;
    }

    // Priority 2 & 3: NASA POWER (historical > 3 days) + NOAA GFS (recent 5
    // days / forecast / trailing stitch for NASA POWER's ~2-day -999 lag).
    std::vector<DynamicalSample> powerSeries;
    const bool wantsPower = (startUtc < now - 3 * 86400LL);
    if (wantsPower) {
        const int64_t powerEnd = std::min(endUtc, now - 86400LL);
        if (powerEnd >= startUtc) {
            fetchNasaPowerSeries(latDeg, lonDeg, startUtc, powerEnd,
                                 powerSeries);
        }
    }

    const bool needsGfs =
        (endUtc >= now - 5 * 86400LL) || powerSeries.empty() ||
        (powerSeries.back().timestampSec < endUtc - 6 * 3600LL);
    std::vector<DynamicalSample> gfsSeries;
    if (needsGfs) {
        const int64_t gfsStart =
            powerSeries.empty()
                ? startUtc
                : std::max(startUtc, powerSeries.back().timestampSec - 3 * 3600LL);
        fetchNoaaGfsSeries(latDeg, lonDeg, gfsStart, endUtc, gfsSeries);
    }

    outSeries = stitchSeries(powerSeries, gfsSeries, 3600);
    if (!outSeries.empty()) {
        std::lock_guard<std::mutex> lock(cacheMutex_);
        memCache_[compKey] =
            CachedSeries{outSeries, computeSeriesMeans(outSeries), false, now};
        return true;
    }

    return false;
}

DynamicalSample DynamicalBaseline::sampleLive(double latDeg, double lonDeg,
                                              int64_t tsSec) const {
    if (!std::isfinite(latDeg) || !std::isfinite(lonDeg) || tsSec <= 0) {
        return DynamicalSample{};
    }

    const int64_t dayStart = (tsSec / 86400LL) * 86400LL;
    const int64_t winStart = dayStart - 86400LL;
    const int64_t winEnd = dayStart + 86400LL;
    const std::string startDate = formatUtcDate(winStart);
    const std::string endDate = formatUtcDate(winEnd);
    const std::string bsKey =
        makeBrightSkyKey(latDeg, lonDeg, startDate, endDate, 0.1);
    const std::string gfsKey = makeGfsKey(latDeg, lonDeg, startDate, endDate);
    const std::string liveKey = "live_" + gfsKey;

    {
        std::lock_guard<std::mutex> lock(cacheMutex_);
        auto it = memCache_.find(liveKey);
        if (it != memCache_.end()) {
            if (it->second.negative) return DynamicalSample{};
            return interpolateSeries(it->second.series, tsSec);
        }
    }

    // Fast local disk-cache check (no network): try BrightSky then NOAA GFS.
    auto tryLoadDisk = [&]() -> std::vector<DynamicalSample> {
        std::error_code ec;
        std::string body;
        std::vector<DynamicalSample> parsed;
        const std::string bsPath = buildCachePath(bsKey, ".json");
        if (std::filesystem::exists(bsPath, ec) &&
            http_utils::readFileString(bsPath, body) && !body.empty() &&
            body != "{\"negative\":true}" &&
            parseBrightSkyJson(body, parsed, nullptr, maxDistMeters_)) {
            return parsed;
        }
        const std::string gfsPath = buildCachePath(gfsKey, ".csv");
        if (std::filesystem::exists(gfsPath, ec) &&
            http_utils::readFileString(gfsPath, body) && !body.empty() &&
            parseNoaaGfsCsv(body, parsed)) {
            return parsed;
        }
        return {};
    };

    if (auto diskSeries = tryLoadDisk(); !diskSeries.empty()) {
        const DynamicalSample out = interpolateSeries(diskSeries, tsSec);
        std::lock_guard<std::mutex> lock(cacheMutex_);
        memCache_[liveKey] = CachedSeries{
            std::move(diskSeries), computeSeriesMeans(diskSeries), false,
            nowEpochSec()};
        return out;
    }

    if (shuttingDown_.load(std::memory_order_acquire)) {
        return DynamicalSample{};
    }

    {
        std::lock_guard<std::mutex> lock(cacheMutex_);
        if (inFlightKeys_.count(liveKey) > 0) {
            return DynamicalSample{};
        }
        inFlightKeys_[liveKey] = true;
    }

    std::lock_guard<std::mutex> tlock(threadMutex_);
    // Reap completed background fetch threads so the vector stays bounded and
    // up to 8 concurrent fetches can always run over the lifetime of the app.
    for (auto it = bgThreads_.begin(); it != bgThreads_.end();) {
        if (it->done && it->done->load(std::memory_order_acquire)) {
            if (it->thread.joinable()) it->thread.join();
            it = bgThreads_.erase(it);
        } else {
            ++it;
        }
    }

    if (activeBgFetches_.load(std::memory_order_acquire) < 8) {
        auto doneFlag = std::make_shared<std::atomic<bool>>(false);
        activeBgFetches_.fetch_add(1, std::memory_order_acq_rel);
        bgThreads_.push_back(BgFetchTask{
            std::thread(
                [this, liveKey, latDeg, lonDeg, winStart, winEnd, doneFlag]() {
                    struct Guard {
                        std::atomic<int> &active;
                        std::shared_ptr<std::atomic<bool>> done;
                        ~Guard() {
                            active.fetch_sub(1, std::memory_order_acq_rel);
                            done->store(true, std::memory_order_release);
                        }
                    } guard{activeBgFetches_, doneFlag};

                    std::vector<DynamicalSample> parsed;
                    const int64_t now = nowEpochSec();
                    if (!shuttingDown_.load(std::memory_order_acquire)) {
                        if (!fetchBrightSkySeries(latDeg, lonDeg, winStart,
                                                  winEnd, 0.1, parsed)) {
                            fetchNoaaGfsSeries(latDeg, lonDeg, winStart, winEnd,
                                               parsed);
                        }
                    }
                    std::lock_guard<std::mutex> lock(cacheMutex_);
                    if (!parsed.empty()) {
                        const DynamicalSeriesMeans means =
                            computeSeriesMeans(parsed);
                        memCache_[liveKey] =
                            CachedSeries{std::move(parsed), means, false, now};
                    }
                    inFlightKeys_.erase(liveKey);
                }),
            doneFlag});
    } else {
        std::lock_guard<std::mutex> lock(cacheMutex_);
        inFlightKeys_.erase(liveKey);
    }

    return DynamicalSample{};
}

bool DynamicalBaseline::sampleLiveAnomaly(double latDeg, double lonDeg,
                                          int64_t tsSec, DynamicalVar var,
                                          double &outAnomaly) const {
    if (!std::isfinite(latDeg) || !std::isfinite(lonDeg) || tsSec <= 0) {
        return false;
    }

    // Ensure cache load or non-blocking background fetch is triggered.
    const DynamicalSample ds = sampleLive(latDeg, lonDeg, tsSec);
    if (!ds.valid) return false;

    const int64_t dayStart = (tsSec / 86400LL) * 86400LL;
    const std::string startDate = formatUtcDate(dayStart - 86400LL);
    const std::string endDate = formatUtcDate(dayStart + 86400LL);
    const std::string liveKey =
        "live_" + makeGfsKey(latDeg, lonDeg, startDate, endDate);

    DynamicalSeriesMeans means;
    {
        std::lock_guard<std::mutex> lock(cacheMutex_);
        auto it = memCache_.find(liveKey);
        if (it == memCache_.end() || it->second.negative) return false;
        means = it->second.means;
    }
    return extractSynopticAnomaly(ds, means, var, outAnomaly);
}
