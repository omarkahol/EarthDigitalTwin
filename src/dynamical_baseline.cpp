#include "dynamical_baseline.hpp"

#include "http_utils.hpp"
#include "mini_json.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <filesystem>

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

} // namespace

DynamicalBaseline::DynamicalBaseline(std::string cacheDir, int maxDistMeters)
    : cacheDir_(std::move(cacheDir)), maxDistMeters_(maxDistMeters) {}

DynamicalBaseline::~DynamicalBaseline() {
    shuttingDown_.store(true, std::memory_order_release);
    std::vector<std::thread> threads;
    {
        std::lock_guard<std::mutex> lock(threadMutex_);
        threads.swap(bgThreads_);
    }
    for (auto &t : threads) {
        if (t.joinable()) t.join();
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
            int64_t offsetSec =
                static_cast<int64_t>(oh) * 3600LL + static_cast<int64_t>(om) * 60LL;
            if (iso[19] == '+') {
                epoch -= offsetSec;
            } else {
                epoch += offsetSec;
            }
        }
    }
    return epoch;
}

bool DynamicalBaseline::parseBrightSkyJson(
    const std::string &jsonBody, std::vector<DynamicalSample> &outSeries,
    double *outMinDistKm) {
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

    const double w = static_cast<double>(tsSec - s0.timestampSec) /
                     static_cast<double>(dt);
    auto interpField = [&](bool h0, double v0, bool h1, double v1,
                           bool &outHas, double &outVal) {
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

std::string DynamicalBaseline::buildUrl(double latDeg, double lonDeg,
                                        const std::string &startDate,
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

std::string DynamicalBaseline::makeKey(double latDeg, double lonDeg,
                                       const std::string &startDate,
                                       const std::string &endDate,
                                       double gridStepDeg) const {
    const double qLat = std::round(latDeg / gridStepDeg) * gridStepDeg;
    const double qLon = std::round(lonDeg / gridStepDeg) * gridStepDeg;
    char buf[160];
    std::snprintf(buf, sizeof(buf), "bs_%.2f_%.2f_%s_%s_d%d", qLat, qLon,
                  startDate.c_str(), endDate.c_str(), maxDistMeters_);
    return std::string(buf);
}

std::string DynamicalBaseline::buildCachePath(const std::string &key) const {
    return (std::filesystem::path(cacheDir_) / (key + ".json")).string();
}

bool DynamicalBaseline::fetchHistoricalSeries(
    double latDeg, double lonDeg, int64_t startUtc, int64_t endUtc,
    std::vector<DynamicalSample> &outSeries) const {
    outSeries.clear();
    if (!std::isfinite(latDeg) || !std::isfinite(lonDeg) || endUtc < startUtc) {
        return false;
    }

    const std::string startDate = formatUtcDate(startUtc);
    const std::string endDate = formatUtcDate(endUtc + 86400);
    const std::string key = makeKey(latDeg, lonDeg, startDate, endDate, 0.01);

    {
        std::lock_guard<std::mutex> lock(cacheMutex_);
        auto it = memCache_.find(key);
        if (it != memCache_.end()) {
            if (it->second.negative) return false;
            outSeries = it->second.series;
            return !outSeries.empty();
        }
    }

    const std::string cachePath = buildCachePath(key);
    const int64_t now = nowEpochSec();
    const int ttlSec = (endUtc > now - 48 * 3600) ? 3600 : 7 * 86400;

    std::string body;
    bool ok = false;
    if (!http_utils::isBypassCache()) {
        std::error_code ec;
        if (std::filesystem::exists(cachePath, ec)) {
            if (http_utils::readFileString(cachePath, body) && !body.empty()) {
                if (body == "{\"negative\":true}") {
                    std::lock_guard<std::mutex> lock(cacheMutex_);
                    memCache_[key] = CachedSeries{{}, true, now};
                    return false;
                }
                ok = parseBrightSkyJson(body, outSeries);
            }
        }
    }

    if (!ok) {
        const std::string url = buildUrl(latDeg, lonDeg, startDate, endDate);
        long httpCode = 0;
        int retryAfter = 0;
        if (http_utils::httpGetWithStatus(url, body, httpCode, retryAfter, 15L,
                                          true)) {
            ok = parseBrightSkyJson(body, outSeries);
            if (ok) {
                http_utils::writeFileStringAtomic(cachePath, body);
            }
        } else if (httpCode == 404) {
            // Outside DWD BrightSky coverage: memoize negative result so we
            // don't re-query repeatedly.
            http_utils::writeFileStringAtomic(cachePath, "{\"negative\":true}");
            std::lock_guard<std::mutex> lock(cacheMutex_);
            memCache_[key] = CachedSeries{{}, true, now};
            return false;
        } else if (http_utils::httpGetCached(url, cachePath, ttlSec, body, 15L)) {
            ok = parseBrightSkyJson(body, outSeries);
        }
    }

    if (ok && !outSeries.empty()) {
        std::lock_guard<std::mutex> lock(cacheMutex_);
        memCache_[key] = CachedSeries{outSeries, false, now};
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
    const std::string startDate = formatUtcDate(dayStart - 86400LL);
    const std::string endDate = formatUtcDate(dayStart + 86400LL);
    const std::string key = makeKey(latDeg, lonDeg, startDate, endDate, 0.1);

    {
        std::lock_guard<std::mutex> lock(cacheMutex_);
        auto it = memCache_.find(key);
        if (it != memCache_.end()) {
            if (it->second.negative) return DynamicalSample{};
            return interpolateSeries(it->second.series, tsSec);
        }
    }

    // Fast local disk-cache check (no network).
    const std::string cachePath = buildCachePath(key);
    std::error_code ec;
    if (std::filesystem::exists(cachePath, ec)) {
        std::string body;
        if (http_utils::readFileString(cachePath, body) && !body.empty()) {
            if (body == "{\"negative\":true}") {
                std::lock_guard<std::mutex> lock(cacheMutex_);
                memCache_[key] = CachedSeries{{}, true, nowEpochSec()};
                return DynamicalSample{};
            }
            std::vector<DynamicalSample> parsed;
            if (parseBrightSkyJson(body, parsed)) {
                {
                    std::lock_guard<std::mutex> lock(cacheMutex_);
                    memCache_[key] =
                        CachedSeries{parsed, false, nowEpochSec()};
                }
                return interpolateSeries(parsed, tsSec);
            }
        }
    }

    if (shuttingDown_.load(std::memory_order_acquire)) {
        return DynamicalSample{};
    }

    {
        std::lock_guard<std::mutex> lock(cacheMutex_);
        if (inFlightKeys_.count(key) > 0) {
            return DynamicalSample{};
        }
        inFlightKeys_[key] = true;
    }

    const std::string url = buildUrl(latDeg, lonDeg, startDate, endDate);
    std::lock_guard<std::mutex> tlock(threadMutex_);
    // Reap finished threads opportunistically? Keep bounded; join in dtor.
    if (bgThreads_.size() < 8) {
        bgThreads_.emplace_back([this, key, cachePath, url]() {
            std::string body;
            long httpCode = 0;
            int retryAfter = 0;
            const int64_t now = nowEpochSec();
            if (!shuttingDown_.load(std::memory_order_acquire) &&
                http_utils::httpGetWithStatus(url, body, httpCode, retryAfter,
                                              10L, true)) {
                std::vector<DynamicalSample> parsed;
                if (parseBrightSkyJson(body, parsed)) {
                    http_utils::writeFileStringAtomic(cachePath, body);
                    std::lock_guard<std::mutex> lock(cacheMutex_);
                    memCache_[key] = CachedSeries{std::move(parsed), false, now};
                    inFlightKeys_.erase(key);
                    return;
                }
            } else if (httpCode == 404) {
                http_utils::writeFileStringAtomic(cachePath,
                                                  "{\"negative\":true}");
                std::lock_guard<std::mutex> lock(cacheMutex_);
                memCache_[key] = CachedSeries{{}, true, now};
                inFlightKeys_.erase(key);
                return;
            }
            std::lock_guard<std::mutex> lock(cacheMutex_);
            inFlightKeys_.erase(key);
        });
    } else {
        std::lock_guard<std::mutex> lock(cacheMutex_);
        inFlightKeys_.erase(key);
    }

    return DynamicalSample{};
}
