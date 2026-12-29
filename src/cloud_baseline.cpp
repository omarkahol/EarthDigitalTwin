#include "cloud_baseline.hpp"

#include "http_utils.hpp"
#include "mini_json.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>

namespace fs = std::filesystem;

namespace {

constexpr int kGlobalTtlSec = 3600;
constexpr int kLocalTtlSec = 1800;
constexpr int kHistTtlSec = 86400 * 30;
constexpr int kGlobalBinMaxAgeSec = 6 * 3600;
constexpr int kBatchSize = 162; // 36*18 = 648 pts -> 4 requests total

int64_t parseIsoHourUtc(const std::string &iso) {
    if (iso.size() < 13) return 0;
    std::tm tm{};
    int y = 0, m = 0, d = 0, h = 0;
    if (std::sscanf(iso.c_str(), "%d-%d-%dT%d", &y, &m, &d, &h) != 4) {
        return 0;
    }
    tm.tm_year = y - 1900;
    tm.tm_mon = m - 1;
    tm.tm_mday = d;
    tm.tm_hour = h;
    tm.tm_min = 0;
    tm.tm_sec = 0;
    return static_cast<int64_t>(timegm(&tm));
}

std::string formatUtcDate(int64_t ts) {
    const std::time_t tt = static_cast<std::time_t>(ts);
    std::tm utc{};
    gmtime_r(&tt, &utc);
    char buf[16];
    std::snprintf(buf, sizeof(buf), "%04d-%02d-%02d", utc.tm_year + 1900,
                  utc.tm_mon + 1, utc.tm_mday);
    return std::string(buf);
}

bool parseOpenMeteoPoint(const mini_json::JsonValue &obj, int64_t &outStartHour,
                         int &outNumHours, std::vector<float> &outTotal,
                         std::vector<float> &outLow, std::vector<float> &outMid,
                         std::vector<float> &outHigh) {
    const auto *hourly = obj.field("hourly");
    if (!hourly || !hourly->isObject()) return false;

    const auto *timeArr = hourly->field("time");
    const auto *totArr = hourly->field("cloud_cover");
    const auto *lowArr = hourly->field("cloud_cover_low");
    const auto *midArr = hourly->field("cloud_cover_mid");
    const auto *highArr = hourly->field("cloud_cover_high");
    if (!timeArr || !totArr || !lowArr || !midArr || !highArr) return false;

    const auto *tVec = timeArr->asArray();
    const auto *totVec = totArr->asArray();
    const auto *lowVec = lowArr->asArray();
    const auto *midVec = midArr->asArray();
    const auto *highVec = highArr->asArray();
    if (!tVec || !totVec || !lowVec || !midVec || !highVec || tVec->empty()) {
        return false;
    }

    const int n = static_cast<int>(
        std::min({tVec->size(), totVec->size(), lowVec->size(), midVec->size(),
                  highVec->size()}));
    if (n <= 0) return false;

    outStartHour = parseIsoHourUtc((*tVec)[0].asString());
    if (outStartHour <= 0) return false;
    outNumHours = n;

    outTotal.resize(n);
    outLow.resize(n);
    outMid.resize(n);
    outHigh.resize(n);
    for (int i = 0; i < n; ++i) {
        auto toFrac = [](const mini_json::JsonValue &v) -> float {
            if (v.isNull()) return 0.0f;
            return std::clamp(static_cast<float>(v.asDouble(0.0) * 0.01),
                              0.0f, 1.0f);
        };
        outTotal[i] = toFrac((*totVec)[i]);
        outLow[i] = toFrac((*lowVec)[i]);
        outMid[i] = toFrac((*midVec)[i]);
        outHigh[i] = toFrac((*highVec)[i]);
    }
    return true;
}

double wrapLon180(double lon) {
    double r = std::fmod(lon + 180.0, 360.0);
    if (r < 0.0) r += 360.0;
    return r - 180.0;
}

CloudSample sampleGridSmooth(const std::vector<float> &total,
                             const std::vector<float> &low,
                             const std::vector<float> &mid,
                             const std::vector<float> &high, int w, int h,
                             int64_t startHourUtc, int numHours, double u,
                             double v, int64_t timestampSec, bool wrapX) {
    CloudSample out;
    if (numHours <= 0 || w < 2 || h < 2) return out;

    // Expire stale cloud forecasts/archives (> 6h outside window)
    const int64_t endHourUtc =
        startHourUtc + static_cast<int64_t>(numHours - 1) * 3600;
    constexpr int64_t kMaxStaleSec = 6 * 3600;
    if (timestampSec < startHourUtc - kMaxStaleSec ||
        timestampSec > endHourUtc + kMaxStaleSec) {
        return out; // out.valid == false
    }

    const double hourF =
        static_cast<double>(timestampSec - startHourUtc) / 3600.0;
    const double hClamped =
        std::clamp(hourF, 0.0, static_cast<double>(numHours - 1));
    const int h0 = static_cast<int>(std::floor(hClamped));
    const int h1 = std::min(numHours - 1, h0 + 1);
    const double th = hClamped - static_cast<double>(h0);

    const double fx = wrapX ? (u - std::floor(u)) * static_cast<double>(w)
                            : std::clamp(u, 0.0, 1.0) * static_cast<double>(w - 1);
    const double fy = std::clamp(v, 0.0, 1.0) * static_cast<double>(h - 1);

    const int ix = static_cast<int>(std::floor(fx));
    const int iy = static_cast<int>(std::floor(fy));
    const double tx = fx - static_cast<double>(ix);
    const double ty = fy - static_cast<double>(iy);

    auto wrapIdxX = [w, wrapX](int x) -> int {
        if (wrapX) {
            int m = x % w;
            return (m < 0) ? (m + w) : m;
        }
        return std::clamp(x, 0, w - 1);
    };
    auto clampIdxY = [h](int y) -> int { return std::clamp(y, 0, h - 1); };

    const int x0 = wrapIdxX(ix);
    const int x1 = wrapIdxX(ix + 1);
    const int y0 = clampIdxY(iy);
    const int y1 = clampIdxY(iy + 1);

    const size_t stride = static_cast<size_t>(w * h);
    auto bilinearAtHour = [&](const std::vector<float> &buf, int hr) -> double {
        const size_t base = static_cast<size_t>(hr) * stride;
        const size_t row0 = base + static_cast<size_t>(y0 * w);
        const size_t row1 = base + static_cast<size_t>(y1 * w);
        const double v00 = buf[row0 + x0];
        const double v10 = buf[row0 + x1];
        const double v01 = buf[row1 + x0];
        const double v11 = buf[row1 + x1];
        const double top = v00 + tx * (v10 - v00);
        const double bot = v01 + tx * (v11 - v01);
        return std::clamp(top + ty * (bot - top), 0.0, 1.0);
    };

    auto sampleChan = [&](const std::vector<float> &buf) -> double {
        const double v0 = bilinearAtHour(buf, h0);
        if (h1 == h0) return v0;
        const double v1 = bilinearAtHour(buf, h1);
        return std::clamp(v0 + th * (v1 - v0), 0.0, 1.0);
    };

    out.total = sampleChan(total);
    out.low = sampleChan(low);
    out.mid = sampleChan(mid);
    out.high = sampleChan(high);
    out.valid = true;
    return out;
}

} // namespace

CloudBaseline::CloudBaseline(std::string cacheDir)
    : cacheDir_(std::move(cacheDir)) {
    loadGlobalBinaryCache();
}

bool CloudBaseline::loadGlobalBinaryCache() {
    const fs::path binPath = fs::path(cacheDir_) / "global.bin";
    std::error_code ec;
    if (!fs::exists(binPath, ec)) return false;
    const auto ftime = fs::last_write_time(binPath, ec);
    if (!ec) {
        const auto ageSec = std::chrono::duration_cast<std::chrono::seconds>(
                                fs::file_time_type::clock::now() - ftime)
                                .count();
        if (ageSec > kGlobalBinMaxAgeSec) return false;
    }
    std::ifstream in(binPath, std::ios::binary);
    if (!in) return false;

    char magic[4]{};
    in.read(magic, 4);
    if (!in || std::memcmp(magic, "CLD2", 4) != 0) return false;

    int32_t lonN = 0, latN = 0, numH = 0;
    int64_t startH = 0;
    in.read(reinterpret_cast<char *>(&lonN), sizeof(lonN));
    in.read(reinterpret_cast<char *>(&latN), sizeof(latN));
    in.read(reinterpret_cast<char *>(&numH), sizeof(numH));
    in.read(reinterpret_cast<char *>(&startH), sizeof(startH));
    if (!in || lonN != kGlobalLon || latN != kGlobalLat || numH <= 0 ||
        numH > 240) {
        return false;
    }

    const size_t totalSize = static_cast<size_t>(numH) * lonN * latN;
    auto grid = std::make_shared<GlobalGrid>();
    grid->startHourUtc = startH;
    grid->numHours = numH;
    grid->total.resize(totalSize);
    grid->low.resize(totalSize);
    grid->mid.resize(totalSize);
    grid->high.resize(totalSize);
    in.read(reinterpret_cast<char *>(grid->total.data()),
            static_cast<std::streamsize>(totalSize * sizeof(float)));
    in.read(reinterpret_cast<char *>(grid->low.data()),
            static_cast<std::streamsize>(totalSize * sizeof(float)));
    in.read(reinterpret_cast<char *>(grid->mid.data()),
            static_cast<std::streamsize>(totalSize * sizeof(float)));
    in.read(reinterpret_cast<char *>(grid->high.data()),
            static_cast<std::streamsize>(totalSize * sizeof(float)));
    if (!in) return false;

    grid->valid = true;
    {
        std::lock_guard<std::mutex> lk(dataMutex_);
        globalGrid_ = grid;
        status_ = "Open-Meteo 3-Layer NWP (cached)";
    }
    hasGlobal_.store(true, std::memory_order_release);
    version_.fetch_add(1, std::memory_order_acq_rel);
    return true;
}

bool CloudBaseline::saveGlobalBinaryCache(const GlobalGrid &grid) const {
    if (!grid.valid || grid.numHours <= 0) return false;
    std::error_code ec;
    fs::create_directories(cacheDir_, ec);
    const fs::path binPath = fs::path(cacheDir_) / "global.bin";
    const fs::path tmpPath = binPath.string() + ".tmp";
    {
        std::ofstream out(tmpPath, std::ios::binary | std::ios::trunc);
        if (!out) return false;
        const char magic[4] = {'C', 'L', 'D', '2'};
        const int32_t lonN = kGlobalLon;
        const int32_t latN = kGlobalLat;
        const int32_t numH = grid.numHours;
        const int64_t startH = grid.startHourUtc;
        out.write(magic, 4);
        out.write(reinterpret_cast<const char *>(&lonN), sizeof(lonN));
        out.write(reinterpret_cast<const char *>(&latN), sizeof(latN));
        out.write(reinterpret_cast<const char *>(&numH), sizeof(numH));
        out.write(reinterpret_cast<const char *>(&startH), sizeof(startH));
        const std::streamsize bytes =
            static_cast<std::streamsize>(grid.total.size() * sizeof(float));
        out.write(reinterpret_cast<const char *>(grid.total.data()), bytes);
        out.write(reinterpret_cast<const char *>(grid.low.data()), bytes);
        out.write(reinterpret_cast<const char *>(grid.mid.data()), bytes);
        out.write(reinterpret_cast<const char *>(grid.high.data()), bytes);
        out.flush();
        if (!out) {
            out.close();
            fs::remove(tmpPath, ec);
            return false;
        }
    }
    fs::rename(tmpPath, binPath, ec);
    if (ec) {
        fs::remove(tmpPath, ec);
        return false;
    }
    return true;
}

CloudBaseline::~CloudBaseline() {
    stop_.store(true, std::memory_order_release);
    std::lock_guard<std::mutex> lock(workerMutex_);
    if (globalWorker_.joinable()) globalWorker_.join();
    if (localWorker_.joinable()) localWorker_.join();
}

void CloudBaseline::refreshGlobalAsync(bool forceRefresh) {
    if (stop_.load(std::memory_order_acquire)) return;
    if (globalFetching_.exchange(true, std::memory_order_acq_rel)) {
        return;
    }

    std::lock_guard<std::mutex> lock(workerMutex_);
    if (globalWorker_.joinable()) globalWorker_.join();
    globalWorker_ = std::thread([this, forceRefresh]() {
        struct PointIdx {
            int latIdx;
            int lonIdx;
            double lat;
            double lon;
        };
        std::vector<PointIdx> pts;
        pts.reserve(kGlobalLat * kGlobalLon);
        for (int r = 0; r < kGlobalLat; ++r) {
            const double lat = 85.0 - r * 10.0;
            for (int c = 0; c < kGlobalLon; ++c) {
                const double lon = -180.0 + c * 10.0;
                pts.push_back({r, c, lat, lon});
            }
        }

        auto grid = std::make_shared<GlobalGrid>();
        const size_t nPts = pts.size();
        int commonNumHours = 0;
        size_t okCount = 0;
        bool prevWasNetFetch = false;

        for (size_t start = 0;
             start < nPts && !stop_.load(std::memory_order_acquire);
             start += kBatchSize) {
            if (prevWasNetFetch) {
                std::this_thread::sleep_for(std::chrono::milliseconds(250));
            }
            const size_t end = std::min(nPts, start + kBatchSize);
            std::ostringstream url;
            url << "https://api.open-meteo.com/v1/forecast?latitude=";
            for (size_t i = start; i < end; ++i) {
                if (i > start) url << ',';
                url << std::fixed << std::setprecision(2) << pts[i].lat;
            }
            url << "&longitude=";
            for (size_t i = start; i < end; ++i) {
                if (i > start) url << ',';
                url << std::fixed << std::setprecision(2) << pts[i].lon;
            }
            url << "&hourly=cloud_cover,cloud_cover_low,cloud_cover_mid,"
                   "cloud_cover_high&forecast_days=1&timezone=GMT";

            std::string cacheFile = cacheDir_ + "/g36x18_b" +
                                    std::to_string(start / kBatchSize) +
                                    ".json";
            std::error_code ec;
            const bool hadCache = !forceRefresh && fs::exists(cacheFile, ec);
            std::string body;
            const int ttl = forceRefresh ? 0 : kGlobalTtlSec;
            const bool fetched = http_utils::httpGetCached(
                url.str(), cacheFile, ttl, body, 25L);
            prevWasNetFetch = !hadCache;
            if (!fetched) {
                continue;
            }

            mini_json::JsonValue root;
            if (!mini_json::parseJson(body, root)) continue;

            std::vector<const mini_json::JsonValue *> items;
            if (const auto *arr = root.asArray()) {
                for (const auto &el : *arr) items.push_back(&el);
            } else if (root.isObject()) {
                items.push_back(&root);
            }

            const size_t count = std::min(items.size(), end - start);
            for (size_t k = 0; k < count; ++k) {
                int64_t sh = 0;
                int nh = 0;
                std::vector<float> tot, lo, mi, hi;
                if (!parseOpenMeteoPoint(*items[k], sh, nh, tot, lo, mi, hi)) {
                    continue;
                }
                if (commonNumHours == 0) {
                    commonNumHours = nh;
                    const size_t totalSize =
                        static_cast<size_t>(nh) * kGlobalLat * kGlobalLon;
                    grid->startHourUtc = sh;
                    grid->numHours = nh;
                    grid->total.assign(totalSize, 0.0f);
                    grid->low.assign(totalSize, 0.0f);
                    grid->mid.assign(totalSize, 0.0f);
                    grid->high.assign(totalSize, 0.0f);
                }
                const int copyHours = std::min(commonNumHours, nh);
                const size_t cellIdx = static_cast<size_t>(
                    pts[start + k].latIdx * kGlobalLon + pts[start + k].lonIdx);
                const size_t stride =
                    static_cast<size_t>(kGlobalLat * kGlobalLon);
                for (int h = 0; h < copyHours; ++h) {
                    const size_t dst = static_cast<size_t>(h) * stride + cellIdx;
                    grid->total[dst] = tot[h];
                    grid->low[dst] = lo[h];
                    grid->mid[dst] = mi[h];
                    grid->high[dst] = hi[h];
                }
                ++okCount;
            }
        }

        if (okCount > 0 && commonNumHours > 0) {
            grid->valid = true;
            {
                std::lock_guard<std::mutex> lk(dataMutex_);
                globalGrid_ = grid;
                status_ = "Open-Meteo 3-Layer NWP (" +
                          std::to_string(okCount) + "/" +
                          std::to_string(nPts) + " pts)";
            }
            if (okCount == nPts) {
                saveGlobalBinaryCache(*grid);
            }
            hasGlobal_.store(true, std::memory_order_release);
            version_.fetch_add(1, std::memory_order_acq_rel);
        } else {
            std::lock_guard<std::mutex> lk(dataMutex_);
            if (!hasGlobal_.load(std::memory_order_acquire)) {
                status_ = "Cloud baseline offline (clear-sky fallback)";
            }
        }
        globalFetching_.store(false, std::memory_order_release);
    });
}

bool CloudBaseline::fetchAndInstallLocalPatch(double minLat, double maxLat,
                                              double nMinLon, double lonSpan,
                                              const std::string &key) {
    if (stop_.load(std::memory_order_acquire)) return false;

    std::ostringstream url;
    url << "https://api.open-meteo.com/v1/forecast?latitude=";
    bool first = true;
    for (int r = 0; r < kLocalDim; ++r) {
        const double lat =
            maxLat - (static_cast<double>(r) / (kLocalDim - 1)) *
                         (maxLat - minLat);
        for (int c = 0; c < kLocalDim; ++c) {
            if (!first) url << ',';
            first = false;
            url << std::fixed << std::setprecision(3) << lat;
        }
    }
    url << "&longitude=";
    first = true;
    for (int r = 0; r < kLocalDim; ++r) {
        for (int c = 0; c < kLocalDim; ++c) {
            const double lon = wrapLon180(
                nMinLon + (static_cast<double>(c) / (kLocalDim - 1)) * lonSpan);
            if (!first) url << ',';
            first = false;
            url << std::fixed << std::setprecision(3) << lon;
        }
    }
    url << "&hourly=cloud_cover,cloud_cover_low,cloud_cover_mid,"
           "cloud_cover_high&forecast_days=1&timezone=GMT";

    const std::string cacheFile = cacheDir_ + "/vp_" + key + ".json";
    std::string body;
    if (!http_utils::httpGetCached(url.str(), cacheFile, kLocalTtlSec, body,
                                   15L)) {
        return false;
    }
    if (stop_.load(std::memory_order_acquire)) return false;

    mini_json::JsonValue root;
    if (!mini_json::parseJson(body, root)) return false;

    std::vector<const mini_json::JsonValue *> items;
    if (const auto *arr = root.asArray()) {
        for (const auto &el : *arr) items.push_back(&el);
    } else if (root.isObject()) {
        items.push_back(&root);
    }
    const size_t expected = static_cast<size_t>(kLocalDim * kLocalDim);
    if (items.size() != expected) return false;

    auto patch = std::make_shared<LocalPatch>();
    patch->minLat = minLat;
    patch->maxLat = maxLat;
    patch->minLon = nMinLon;
    patch->maxLon = wrapLon180(nMinLon + lonSpan);
    patch->fetchedAtSec = static_cast<int64_t>(std::time(nullptr));

    int okCount = 0;
    for (size_t i = 0; i < expected; ++i) {
        int64_t sh = 0;
        int nh = 0;
        std::vector<float> tot, lo, mi, hi;
        if (!parseOpenMeteoPoint(*items[i], sh, nh, tot, lo, mi, hi)) {
            continue;
        }
        if (patch->numHours == 0) {
            patch->startHourUtc = sh;
            patch->numHours = nh;
            const size_t sz = static_cast<size_t>(nh) * expected;
            patch->total.assign(sz, 0.0f);
            patch->low.assign(sz, 0.0f);
            patch->mid.assign(sz, 0.0f);
            patch->high.assign(sz, 0.0f);
        }
        const int ch = std::min(patch->numHours, nh);
        for (int h = 0; h < ch; ++h) {
            const size_t dst = static_cast<size_t>(h) * expected + i;
            patch->total[dst] = tot[h];
            patch->low[dst] = lo[h];
            patch->mid[dst] = mi[h];
            patch->high[dst] = hi[h];
        }
        ++okCount;
    }

    if (okCount <= static_cast<int>(expected) / 2) return false;

    patch->valid = true;
    {
        std::lock_guard<std::mutex> lk(dataMutex_);
        localPatch_ = patch;
    }
    {
        std::lock_guard<std::mutex> lk(vpMutex_);
        lastVpKey_ = key;
    }
    version_.fetch_add(1, std::memory_order_acq_rel);
    return true;
}

void CloudBaseline::refreshViewportAsync(double minLat, double maxLat,
                                         double minLon, double maxLon) {
    if (stop_.load(std::memory_order_acquire)) return;
    minLat = std::clamp(minLat, -85.0, 85.0);
    maxLat = std::clamp(maxLat, -85.0, 85.0);
    const double nMinLon = wrapLon180(minLon);
    const double nMaxLon = wrapLon180(maxLon);
    const double lonSpan = (nMaxLon >= nMinLon)
                               ? (nMaxLon - nMinLon)
                               : (360.0 - (nMinLon - nMaxLon));
    if (maxLat <= minLat || lonSpan <= 1e-4) return;

    char keyBuf[96];
    std::snprintf(keyBuf, sizeof(keyBuf), "%.1f_%.1f_%.1f_%.1f", minLat, maxLat,
                  nMinLon, nMaxLon);
    const std::string key(keyBuf);
    {
        std::lock_guard<std::mutex> lk(vpMutex_);
        if (key == lastVpKey_) return;
    }
    if (localFetching_.exchange(true, std::memory_order_acq_rel)) {
        return;
    }

    std::lock_guard<std::mutex> lock(workerMutex_);
    if (localWorker_.joinable()) localWorker_.join();
    localWorker_ = std::thread([this, minLat, maxLat, nMinLon, lonSpan, key]() {
        fetchAndInstallLocalPatch(minLat, maxLat, nMinLon, lonSpan, key);
        localFetching_.store(false, std::memory_order_release);
    });
}

bool CloudBaseline::refreshLocalPatchSync(double minLat, double maxLat,
                                          double minLon, double maxLon) {
    if (stop_.load(std::memory_order_acquire)) return false;
    minLat = std::clamp(minLat, -85.0, 85.0);
    maxLat = std::clamp(maxLat, -85.0, 85.0);
    const double nMinLon = wrapLon180(minLon);
    const double nMaxLon = wrapLon180(maxLon);
    const double lonSpan = (nMaxLon >= nMinLon)
                               ? (nMaxLon - nMinLon)
                               : (360.0 - (nMinLon - nMaxLon));
    if (maxLat <= minLat || lonSpan <= 1e-4) return false;

    const int64_t nowSec = static_cast<int64_t>(std::time(nullptr));
    {
        std::lock_guard<std::mutex> lk(dataMutex_);
        const auto &lp = localPatch_;
        if (lp && lp->valid && lp->numHours > 0 &&
            (nowSec - lp->fetchedAtSec) < kLocalTtlSec &&
            minLat >= lp->minLat - 1e-6 && maxLat <= lp->maxLat + 1e-6) {
            const double pMin = wrapLon180(lp->minLon);
            const double pMax = wrapLon180(lp->maxLon);
            const double pSpan = (pMax >= pMin) ? (pMax - pMin)
                                                : (360.0 - (pMin - pMax));
            double offset = nMinLon - pMin;
            if (offset < 0.0) offset += 360.0;
            if (offset + lonSpan <= pSpan + 1e-6) {
                return true;
            }
        }
    }

    char keyBuf[96];
    std::snprintf(keyBuf, sizeof(keyBuf), "%.1f_%.1f_%.1f_%.1f", minLat, maxLat,
                  nMinLon, nMaxLon);
    return fetchAndInstallLocalPatch(minLat, maxLat, nMinLon, lonSpan,
                                     std::string(keyBuf));
}

void CloudBaseline::clearLocalPatch() {
    bool hadPatch = false;
    {
        std::lock_guard<std::mutex> lk(dataMutex_);
        if (localPatch_) {
            localPatch_.reset();
            hadPatch = true;
        }
    }
    {
        std::lock_guard<std::mutex> lk(vpMutex_);
        lastVpKey_.clear();
    }
    if (hadPatch) {
        version_.fetch_add(1, std::memory_order_acq_rel);
    }
}

CloudSample CloudBaseline::sample(double latDeg, double lonDeg,
                                  int64_t timestampSec) const {
    std::shared_ptr<const GlobalGrid> g;
    std::shared_ptr<const LocalPatch> lp;
    {
        std::lock_guard<std::mutex> lk(dataMutex_);
        g = globalGrid_;
        lp = localPatch_;
    }

    CloudSample globalSample;
    if (g && g->valid) {
        const double u = (wrapLon180(lonDeg) + 180.0) / 360.0;
        const double v = (85.0 - std::clamp(latDeg, -85.0, 85.0)) / 170.0;
        globalSample = sampleGridSmooth(
            g->total, g->low, g->mid, g->high, kGlobalLon, kGlobalLat,
            g->startHourUtc, g->numHours, u, v, timestampSec, true);
    }

    if (lp && lp->valid && latDeg >= lp->minLat && latDeg <= lp->maxLat) {
        const double wLon = wrapLon180(lonDeg);
        const double nMinLon = wrapLon180(lp->minLon);
        const double nMaxLon = wrapLon180(lp->maxLon);
        const bool inLon = (nMaxLon >= nMinLon)
                               ? (wLon >= nMinLon && wLon <= nMaxLon)
                               : (wLon >= nMinLon || wLon <= nMaxLon);
        if (inLon) {
            const double lonSpan = (nMaxLon >= nMinLon)
                                       ? (nMaxLon - nMinLon)
                                       : (360.0 - (nMinLon - nMaxLon));
            double dLon = wLon - nMinLon;
            if (dLon < 0.0) dLon += 360.0;
            const double u = dLon / std::max(1e-4, lonSpan);
            const double v = (lp->maxLat - latDeg) /
                             std::max(1e-4, lp->maxLat - lp->minLat);
            CloudSample loc = sampleGridSmooth(
                lp->total, lp->low, lp->mid, lp->high, kLocalDim, kLocalDim,
                lp->startHourUtc, lp->numHours, u, v, timestampSec, false);
            if (loc.valid) {
                if (!globalSample.valid) return loc;
                constexpr double kMargin = 0.18;
                auto feather = [](double t) {
                    const double d = std::min(t, 1.0 - t);
                    if (d >= kMargin) return 1.0;
                    const double x = std::clamp(d / kMargin, 0.0, 1.0);
                    return 0.5 - 0.5 * std::cos(3.14159265358979323846 * x);
                };
                const double w = feather(u) * feather(v);
                CloudSample blended;
                blended.total =
                    globalSample.total + w * (loc.total - globalSample.total);
                blended.low =
                    globalSample.low + w * (loc.low - globalSample.low);
                blended.mid =
                    globalSample.mid + w * (loc.mid - globalSample.mid);
                blended.high =
                    globalSample.high + w * (loc.high - globalSample.high);
                blended.valid = true;
                return blended;
            }
        }
    }

    return globalSample;
}

bool CloudBaseline::fetchHistoricalSeries(
    double latDeg, double lonDeg, int64_t startUtc, int64_t endUtc,
    int64_t &outStartHourUtc, std::vector<CloudSample> &outHourly) const {
    outHourly.clear();
    const std::string startStr = formatUtcDate(startUtc);
    const std::string endStr = formatUtcDate(endUtc);
    const int64_t nowSec = static_cast<int64_t>(std::time(nullptr));
    const bool useForecastApi = (startUtc >= nowSec - 85 * 86400);

    auto tryFetch = [&](bool forecastApi) -> bool {
        std::ostringstream url;
        url << (forecastApi ? "https://api.open-meteo.com/v1/forecast?latitude="
                            : "https://archive-api.open-meteo.com/v1/archive?latitude=")
            << std::fixed << std::setprecision(3) << latDeg << "&longitude="
            << std::fixed << std::setprecision(3) << lonDeg
            << "&start_date=" << startStr << "&end_date=" << endStr
            << "&hourly=cloud_cover,cloud_cover_low,cloud_cover_mid,"
               "cloud_cover_high&timezone=GMT";

        char keyBuf[112];
        std::snprintf(keyBuf, sizeof(keyBuf), "%s_%.2f_%.2f_%s_%s.json",
                      forecastApi ? "fc_hist" : "hist", latDeg, lonDeg,
                      startStr.c_str(), endStr.c_str());
        const std::string cacheFile = cacheDir_ + "/hist/" + keyBuf;
        const int ttl =
            (forecastApi && endUtc >= nowSec - 86400) ? kLocalTtlSec : kHistTtlSec;

        std::string body;
        if (!http_utils::httpGetCached(url.str(), cacheFile, ttl, body, 25L)) {
            return false;
        }
        mini_json::JsonValue root;
        if (!mini_json::parseJson(body, root)) return false;

        int64_t sh = 0;
        int nh = 0;
        std::vector<float> tot, lo, mi, hi;
        if (!parseOpenMeteoPoint(root, sh, nh, tot, lo, mi, hi)) return false;

        outStartHourUtc = sh;
        outHourly.resize(nh);
        for (int i = 0; i < nh; ++i) {
            outHourly[i] = CloudSample{tot[i], lo[i], mi[i], hi[i], true};
        }
        return true;
    };

    if (useForecastApi) {
        if (tryFetch(true)) return true;
        if (endUtc <= nowSec - 5 * 86400) {
            return tryFetch(false);
        }
        return false;
    }
    return tryFetch(false);
}

CloudSample CloudBaseline::sampleHistorical(double latDeg, double lonDeg,
                                            int64_t timestampSec) const {
    int64_t sh = 0;
    std::vector<CloudSample> hourly;
    if (!fetchHistoricalSeries(latDeg, lonDeg, timestampSec, timestampSec, sh,
                               hourly) ||
        hourly.empty()) {
        return CloudSample{};
    }
    const double hF = static_cast<double>(timestampSec - sh) / 3600.0;
    const double hC =
        std::clamp(hF, 0.0, static_cast<double>(hourly.size() - 1));
    const size_t i0 = static_cast<size_t>(std::floor(hC));
    const size_t i1 = std::min(hourly.size() - 1, i0 + 1);
    const double t = hC - static_cast<double>(i0);
    CloudSample out;
    out.total = hourly[i0].total + t * (hourly[i1].total - hourly[i0].total);
    out.low = hourly[i0].low + t * (hourly[i1].low - hourly[i0].low);
    out.mid = hourly[i0].mid + t * (hourly[i1].mid - hourly[i0].mid);
    out.high = hourly[i0].high + t * (hourly[i1].high - hourly[i0].high);
    out.valid = true;
    return out;
}

std::string CloudBaseline::statusSummary() const {
    std::lock_guard<std::mutex> lk(dataMutex_);
    return status_;
}

CloudDataset::CloudDataset(std::shared_ptr<CloudBaseline> cloud)
    : cloud_(std::move(cloud)) {
    cfg_.id = "clouds";
    cfg_.name = "Cloud Cover";
    cfg_.unit = "%";
    cfg_.minVal = 0.0;
    cfg_.maxVal = 100.0;
    cfg_.uncertaintyFadeScale = 25.0;
    cfg_.useElevationPrior = false;
    cfg_.useLatitudeBaseline = false;
}

bool CloudDataset::fetchOrUpdate(const std::string &) {
    if (cloud_) {
        cloud_->refreshGlobalAsync(false);
    }
    return true;
}
