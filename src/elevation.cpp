#include "elevation.hpp"

#include "stb_image.h"
#include "tile_id.hpp"

#include <curl/curl.h>

#include <algorithm>
#include <atomic>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <mutex>
#include <thread>
#include <utility>

namespace fs = std::filesystem;

namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr const char *kUserAgent = "EarthMeteoViewer/0.1 (SDL3-GPU)";
constexpr uint8_t kGlobalZoom = 2;
constexpr uint32_t kGlobalDim = 1u << kGlobalZoom; // 4

double wrapLonDeg(double lonDeg) {
    double lon = std::fmod(lonDeg + 180.0, 360.0);
    if (lon < 0.0) lon += 360.0;
    return lon - 180.0;
}

double lonToTileXLocal(double lonDeg, uint8_t z) {
    const double n = static_cast<double>(1u << z);
    const double lon = wrapLonDeg(lonDeg);
    return (lon + 180.0) / 360.0 * n;
}

double latToTileYLocal(double latDeg, uint8_t z) {
    const double clamped =
        std::clamp(latDeg, -kMaxMercatorLatDeg, kMaxMercatorLatDeg);
    const double rad = clamped * (kPi / 180.0);
    const double n = static_cast<double>(1u << z);
    return (1.0 - std::asinh(std::tan(rad)) / kPi) * 0.5 * n;
}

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

size_t curlWriteVecCallback(void *ptr, size_t size, size_t nmemb,
                            void *userdata) {
    const size_t total = size * nmemb;
    auto *out = static_cast<std::vector<uint8_t> *>(userdata);
    const auto *bytes = static_cast<const uint8_t *>(ptr);
    out->insert(out->end(), bytes, bytes + total);
    return total;
}

bool httpGetBytes(const std::string &url, std::vector<uint8_t> &outBytes) {
    ensureCurlGlobalInit();
    CURL *curl = threadLocalCurl();
    if (!curl) return false;

    outBytes.clear();
    curl_easy_reset(curl);
    curl_easy_setopt(curl, CURLOPT_URL, url.c_str());
    curl_easy_setopt(curl, CURLOPT_USERAGENT, kUserAgent);
    curl_easy_setopt(curl, CURLOPT_FOLLOWLOCATION, 1L);
    curl_easy_setopt(curl, CURLOPT_CONNECTTIMEOUT, 5L);
    curl_easy_setopt(curl, CURLOPT_TIMEOUT, 15L);
    curl_easy_setopt(curl, CURLOPT_WRITEFUNCTION, curlWriteVecCallback);
    curl_easy_setopt(curl, CURLOPT_WRITEDATA, &outBytes);
    curl_easy_setopt(curl, CURLOPT_NOSIGNAL, 1L);

    const CURLcode res = curl_easy_perform(curl);
    long httpCode = 0;
    curl_easy_getinfo(curl, CURLINFO_RESPONSE_CODE, &httpCode);
    return (res == CURLE_OK) && (httpCode >= 200 && httpCode < 300) &&
           !outBytes.empty();
}

bool readFileBytes(const fs::path &path, std::vector<uint8_t> &outBytes) {
    std::ifstream in(path, std::ios::binary | std::ios::ate);
    if (!in) return false;
    const auto sz = in.tellg();
    if (sz <= 0) return false;
    outBytes.resize(static_cast<size_t>(sz));
    in.seekg(0, std::ios::beg);
    in.read(reinterpret_cast<char *>(outBytes.data()), sz);
    return static_cast<bool>(in);
}

bool writeFileBytesAtomic(const fs::path &path,
                          const std::vector<uint8_t> &data) {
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
            out.write(reinterpret_cast<const char *>(data.data()),
                      static_cast<std::streamsize>(data.size()));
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

} // namespace

ElevationService::ElevationService(std::string cacheDir)
    : cacheDir_(std::move(cacheDir)) {}

bool ElevationService::loadOrFetchTile(uint8_t z, uint32_t x, uint32_t y,
                                       DecodedTile &outTile) const {
    const fs::path diskPath = fs::path(cacheDir_) / "terrarium" /
                              std::to_string(z) / std::to_string(x) /
                              (std::to_string(y) + ".png");

    std::vector<uint8_t> pngBytes;
    bool loadedFromDisk = readFileBytes(diskPath, pngBytes);

    if (!loadedFromDisk) {
        const std::string url =
            "https://s3.amazonaws.com/elevation-tiles-prod/terrarium/" +
            std::to_string(z) + "/" + std::to_string(x) + "/" +
            std::to_string(y) + ".png";
        if (!httpGetBytes(url, pngBytes)) {
            return false;
        }
        writeFileBytesAtomic(diskPath, pngBytes);
    }

    int w = 0;
    int h = 0;
    int comp = 0;
    unsigned char *rgb = stbi_load_from_memory(
        pngBytes.data(), static_cast<int>(pngBytes.size()), &w, &h, &comp, 3);
    if (!rgb || w <= 0 || h <= 0) {
        if (rgb) stbi_image_free(rgb);
        // If disk cache was corrupted, remove it so next attempt can re-fetch
        if (loadedFromDisk) {
            std::error_code ec;
            fs::remove(diskPath, ec);
        }
        return false;
    }

    outTile.width = w;
    outTile.height = h;
    const size_t pixelCount = static_cast<size_t>(w) * static_cast<size_t>(h);
    outTile.elevations.resize(pixelCount);

    for (size_t i = 0; i < pixelCount; ++i) {
        const double r = static_cast<double>(rgb[i * 3 + 0]);
        const double g = static_cast<double>(rgb[i * 3 + 1]);
        const double b = static_cast<double>(rgb[i * 3 + 2]);
        const double elevMeters = (r * 256.0 + g + b / 256.0) - 32768.0;
        outTile.elevations[i] = static_cast<float>(elevMeters);
    }

    stbi_image_free(rgb);
    return true;
}

double ElevationService::sampleTileBilinear(const DecodedTile &tile,
                                            double fracX, double fracY) {
    if (!tile.valid()) return 0.0;

    const double px =
        std::clamp(fracX * static_cast<double>(tile.width) - 0.5, 0.0,
                   static_cast<double>(tile.width - 1));
    const double py =
        std::clamp(fracY * static_cast<double>(tile.height) - 0.5, 0.0,
                   static_cast<double>(tile.height - 1));

    const int x0 = static_cast<int>(std::floor(px));
    const int y0 = static_cast<int>(std::floor(py));
    const int x1 = std::min(x0 + 1, tile.width - 1);
    const int y1 = std::min(y0 + 1, tile.height - 1);
    const double tx = px - static_cast<double>(x0);
    const double ty = py - static_cast<double>(y0);

    const auto at = [&](int x, int y) -> double {
        return static_cast<double>(
            tile.elevations[static_cast<size_t>(y) * tile.width +
                            static_cast<size_t>(x)]);
    };

    const double v00 = at(x0, y0);
    const double v10 = at(x1, y0);
    const double v01 = at(x0, y1);
    const double v11 = at(x1, y1);

    const double v0 = v00 + (v10 - v00) * tx;
    const double v1 = v01 + (v11 - v01) * tx;
    return v0 + (v1 - v0) * ty;
}

int ElevationService::preloadGlobal() {
    constexpr size_t kNumGlobal = kGlobalDim * kGlobalDim; // 16
    std::vector<DecodedTile> loaded(kNumGlobal);
    std::atomic<int> loadedCount{0};

    // Fetch/decode the 16 z=2 tiles across 4 worker threads (1 row per thread)
    std::vector<std::thread> workers;
    workers.reserve(kGlobalDim);
    for (uint32_t y = 0; y < kGlobalDim; ++y) {
        workers.emplace_back([this, y, &loaded, &loadedCount]() {
            for (uint32_t x = 0; x < kGlobalDim; ++x) {
                DecodedTile tile;
                if (loadOrFetchTile(kGlobalZoom, x, y, tile)) {
                    loaded[y * kGlobalDim + x] = std::move(tile);
                    loadedCount.fetch_add(1, std::memory_order_relaxed);
                }
            }
        });
    }
    for (auto &t : workers) {
        if (t.joinable()) t.join();
    }

    const int count = loadedCount.load(std::memory_order_relaxed);
    {
        std::unique_lock<std::shared_mutex> lock(globalMutex_);
        globalTiles_ = std::move(loaded);
        globalReady_.store(count > 0, std::memory_order_release);
    }
    return count;
}

bool ElevationService::isGlobalReady() const {
    return globalReady_.load(std::memory_order_acquire);
}

double ElevationService::sampleGlobal(double latDeg, double lonDeg) const {
    if (!globalReady_.load(std::memory_order_acquire)) {
        return 0.0;
    }

    std::shared_lock<std::shared_mutex> lock(globalMutex_);
    if (globalTiles_.size() != kGlobalDim * kGlobalDim) {
        return 0.0;
    }

    // Determine tile pixel dimensions from the first valid tile (typically 256)
    int tileW = 0;
    int tileH = 0;
    for (const auto &t : globalTiles_) {
        if (t.valid()) {
            tileW = t.width;
            tileH = t.height;
            break;
        }
    }
    if (tileW <= 0 || tileH <= 0) return 0.0;

    const double tx = lonToTileXLocal(lonDeg, kGlobalZoom);
    const double ty = latToTileYLocal(latDeg, kGlobalZoom);

    const int totalW = static_cast<int>(kGlobalDim) * tileW;
    const int totalH = static_cast<int>(kGlobalDim) * tileH;

    const double gx = tx * static_cast<double>(tileW) - 0.5;
    const double gy = std::clamp(ty * static_cast<double>(tileH) - 0.5, 0.0,
                                 static_cast<double>(totalH - 1));

    const double fx0 = std::floor(gx);
    const double fy0 = std::floor(gy);
    const double wx = gx - fx0;
    const double wy = gy - fy0;

    auto wrapX = [totalW](int x) -> int {
        int m = x % totalW;
        return m < 0 ? m + totalW : m;
    };

    const int x0 = wrapX(static_cast<int>(fx0));
    const int x1 = wrapX(x0 + 1);
    const int y0 = std::clamp(static_cast<int>(fy0), 0, totalH - 1);
    const int y1 = std::min(y0 + 1, totalH - 1);

    auto samplePixel = [&](int px, int py, double &outVal) -> bool {
        const uint32_t tileX = static_cast<uint32_t>(px / tileW);
        const uint32_t tileY = static_cast<uint32_t>(py / tileH);
        const auto &tile = globalTiles_[tileY * kGlobalDim + tileX];
        if (!tile.valid() || tile.width != tileW || tile.height != tileH) {
            return false;
        }
        const int lx = px % tileW;
        const int ly = py % tileH;
        outVal = static_cast<double>(
            tile.elevations[static_cast<size_t>(ly) * tile.width +
                            static_cast<size_t>(lx)]);
        return true;
    };

    double v00 = 0.0, v10 = 0.0, v01 = 0.0, v11 = 0.0;
    const bool ok00 = samplePixel(x0, y0, v00);
    const bool ok10 = samplePixel(x1, y0, v10);
    const bool ok01 = samplePixel(x0, y1, v01);
    const bool ok11 = samplePixel(x1, y1, v11);

    if (ok00 && ok10 && ok01 && ok11) {
        const double v0 = v00 + (v10 - v00) * wx;
        const double v1 = v01 + (v11 - v01) * wx;
        return v0 + (v1 - v0) * wy;
    }

    // Partial fallback if some global tiles were unavailable
    double sum = 0.0;
    int cnt = 0;
    if (ok00) { sum += v00; ++cnt; }
    if (ok10) { sum += v10; ++cnt; }
    if (ok01) { sum += v01; ++cnt; }
    if (ok11) { sum += v11; ++cnt; }
    return cnt > 0 ? (sum / static_cast<double>(cnt)) : 0.0;
}

double ElevationService::metersPerPixelAtZoom(uint8_t zoom, double latDeg) {
    constexpr double kEquatorialMetersPerPxZ0 = 156543.03392804097;
    const double cosLat = std::max(0.05, std::cos(latDeg * (kPi / 180.0)));
    return (kEquatorialMetersPerPxZ0 * cosLat) /
           static_cast<double>(1u << std::min<uint8_t>(zoom, 20));
}

uint8_t ElevationService::zoomForResolutionMeters(double targetMeters,
                                                  double latDeg,
                                                  uint8_t minZoom,
                                                  uint8_t maxZoom) {
    constexpr double kEquatorialMetersPerPxZ0 = 156543.03392804097;
    const double cosLat = std::max(0.05, std::cos(latDeg * (kPi / 180.0)));
    const double denom = std::max(1.0, targetMeters);
    const double zFloat =
        std::ceil(std::log2((kEquatorialMetersPerPxZ0 * cosLat) / denom));
    const int zInt = static_cast<int>(zFloat);
    return static_cast<uint8_t>(
        std::clamp(zInt, static_cast<int>(minZoom), static_cast<int>(maxZoom)));
}

std::shared_ptr<const ElevationService::DecodedTile>
ElevationService::fetchOrGetDetailTile(uint8_t z, uint32_t tx, uint32_t ty) {
    const uint64_t key = tileKey(z, tx, ty);
    {
        std::lock_guard<std::mutex> lock(detailMutex_);
        if (const auto it = detailCache_.find(key); it != detailCache_.end()) {
            detailLru_.splice(detailLru_.begin(), detailLru_,
                              it->second.lruIt);
            return (it->second.tile && it->second.tile->valid())
                       ? it->second.tile
                       : nullptr;
        }
    }

    auto fetched = std::make_shared<DecodedTile>();
    const bool ok = loadOrFetchTile(z, tx, ty, *fetched);
    const bool validTile = ok && fetched->valid();
    std::shared_ptr<const DecodedTile> stored =
        validTile ? std::shared_ptr<const DecodedTile>(std::move(fetched))
                  : nullptr;

    {
        std::lock_guard<std::mutex> lock(detailMutex_);
        if (const auto it = detailCache_.find(key); it != detailCache_.end()) {
            detailLru_.splice(detailLru_.begin(), detailLru_,
                              it->second.lruIt);
            return (it->second.tile && it->second.tile->valid())
                       ? it->second.tile
                       : nullptr;
        }
        if (detailCache_.size() >= kMaxDetailTilesInRam &&
            !detailLru_.empty()) {
            const uint64_t oldest = detailLru_.back();
            detailLru_.pop_back();
            detailCache_.erase(oldest);
        }
        detailLru_.push_front(key);
        detailCache_.emplace(key, DetailCacheEntry{stored, detailLru_.begin()});
    }
    return stored;
}

double ElevationService::sampleDetailed(double latDeg, double lonDeg,
                                        uint8_t zoom) {
    const uint8_t startZoom = std::min<uint8_t>(zoom, 14);
    if (startZoom <= kGlobalZoom && isGlobalReady()) {
        return sampleGlobal(latDeg, lonDeg);
    }

    for (int zInt = static_cast<int>(startZoom);
         zInt > static_cast<int>(kGlobalZoom); --zInt) {
        const uint8_t z = static_cast<uint8_t>(zInt);
        const uint32_t n = 1u << z;
        const double fx = lonToTileXLocal(lonDeg, z);
        const double fy = latToTileYLocal(latDeg, z);

        const double floorX = std::floor(fx);
        const double floorY = std::floor(fy);

        const int xi = static_cast<int>(floorX) % static_cast<int>(n);
        const uint32_t tx = static_cast<uint32_t>(
            xi < 0 ? xi + static_cast<int>(n) : xi);
        const uint32_t ty = static_cast<uint32_t>(
            std::clamp(static_cast<int>(floorY), 0, static_cast<int>(n) - 1));

        const auto centerTile = fetchOrGetDetailTile(z, tx, ty);
        if (!centerTile) {
            continue;
        }

        const int tileW = centerTile->width;
        const int tileH = centerTile->height;
        const int totalW = static_cast<int>(n) * tileW;
        const int totalH = static_cast<int>(n) * tileH;

        const double gx = fx * static_cast<double>(tileW) - 0.5;
        const double gy = std::clamp(fy * static_cast<double>(tileH) - 0.5, 0.0,
                                     static_cast<double>(totalH - 1));

        const double fx0 = std::floor(gx);
        const double fy0 = std::floor(gy);
        const double wx = gx - fx0;
        const double wy = gy - fy0;

        auto wrapX = [totalW](int x) -> int {
            int m = x % totalW;
            return m < 0 ? m + totalW : m;
        };

        const int x0 = wrapX(static_cast<int>(fx0));
        const int x1 = wrapX(x0 + 1);
        const int y0 = std::clamp(static_cast<int>(fy0), 0, totalH - 1);
        const int y1 = std::min(y0 + 1, totalH - 1);

        auto samplePixel = [&](int px, int py) -> double {
            const uint32_t ptx = static_cast<uint32_t>(px / tileW);
            const uint32_t pty = static_cast<uint32_t>(py / tileH);
            const int lx = px % tileW;
            const int ly = py % tileH;
            if (ptx == tx && pty == ty) {
                return static_cast<double>(
                    centerTile->elevations[static_cast<size_t>(ly) * tileW +
                                           static_cast<size_t>(lx)]);
            }
            const auto adjTile = fetchOrGetDetailTile(z, ptx, pty);
            if (adjTile && adjTile->width == tileW &&
                adjTile->height == tileH) {
                return static_cast<double>(
                    adjTile->elevations[static_cast<size_t>(ly) * tileW +
                                        static_cast<size_t>(lx)]);
            }
            // Fallback to nearest edge pixel of center tile
            const int cx = std::clamp(px - static_cast<int>(tx) * tileW, 0,
                                      tileW - 1);
            const int cy = std::clamp(py - static_cast<int>(ty) * tileH, 0,
                                      tileH - 1);
            return static_cast<double>(
                centerTile->elevations[static_cast<size_t>(cy) * tileW +
                                       static_cast<size_t>(cx)]);
        };

        const double v00 = samplePixel(x0, y0);
        const double v10 = samplePixel(x1, y0);
        const double v01 = samplePixel(x0, y1);
        const double v11 = samplePixel(x1, y1);
        const double v0 = v00 + (v10 - v00) * wx;
        const double v1 = v01 + (v11 - v01) * wx;
        return v0 + (v1 - v0) * wy;
    }

    return sampleGlobal(latDeg, lonDeg);
}
