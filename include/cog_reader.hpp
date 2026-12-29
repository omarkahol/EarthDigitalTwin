#pragma once

#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <list>
#include <memory>
#include <mutex>
#include <string>
#include <unordered_map>
#include <vector>

// Lightweight Cloud-Optimized GeoTIFF (COG) / tiled & strip GeoTIFF reader
// using libcurl HTTP Range requests (with thread-local keep-alive) + zlib
// DEFLATE decompression + atomic disk cache + thread-safe LRU RAM cache.
// Supports both remote HTTP(S) URLs and local file paths, Classic TIFF (42)
// and BigTIFF (43), tiled and strip-based layouts, horizontal differencing
// predictor (2), expanding-ring NODATA fill, 4-strip slab coalescing, and an
// optional fast 0.5-deg global coarse overview cache.
class CogReader {
  public:
    CogReader() = default;

    // Opens a remote HTTP(S) GeoTIFF or local file path and parses its TIFF
    // IFD metadata (cached on disk under `<cacheDir>/<urlHash>/meta.bin`).
    bool open(const std::string &urlOrPath,
              const std::string &cacheDir = ".cache/baselines/cog");

    bool isOpen() const { return open_; }

    // Optional extra value to treat as NODATA (e.g., 65535.0 for uint16 fill).
    void setExtraNoData(double val);

    uint32_t width() const { return width_; }
    uint32_t height() const { return height_; }
    uint32_t blockWidth() const { return blockWidth_; }
    uint32_t blockHeight() const { return blockHeight_; }
    bool isTiled() const { return isTiled_; }
    bool hasNoData() const { return hasNoData_; }
    double noDataValue() const { return noDataValue_; }
    double gdalScale() const { return gdalScale_; }
    double gdalOffset() const { return gdalOffset_; }
    bool hasGdalScaleOffset() const { return hasGdalScaleOffset_; }

    // Thread-safe full-resolution bilinear sample at (latDeg, lonDeg) returning
    // the raw unscaled pixel value. Ignores NODATA corners and performs a
    // smooth distance-weighted search (radius 1..4 pixels) if all 4 corners
    // are NODATA.
    bool sampleRaw(double latDeg, double lonDeg, double &outVal) const;

    // Same as sampleRaw(), also returning the continuous distance (in pixels,
    // 0 on interior land, up to 4.0 offshore) from the nearest valid pixel for
    // seamless coastal blending into the coarse overview.
    bool sampleRawWithDist(double latDeg, double lonDeg, double &outVal,
                           double &outEdgeDistPx) const;

    // Thread-safe full-resolution bilinear sample applying GDAL_METADATA
    // scale & offset if present (`raw * scale + offset`).
    bool sample(double latDeg, double lonDeg, double &outVal) const;

    // Thread-safe fast 0.5-deg lon x 1.0-deg lat (720x180) global coarse overview sample.
    // Lazily builds and caches `coarse.bin` (~500 KB) on disk from 180 parallel
    // strips on first call (~0.8-1.5s cold, ~1ms warm) so global grids and
    // thousands of stations evaluate in milliseconds with zero per-station HTTP.
    bool sampleRawCoarse(double latDeg, double lonDeg, double &outVal) const;
    bool sampleCoarse(double latDeg, double lonDeg, double &outVal) const;

  private:
    bool readBytes(uint64_t offset, uint64_t length,
                   std::vector<uint8_t> &out) const;
    bool parseTiffHeader();
    bool loadMetaCache(const std::string &metaPath);
    void saveMetaCache(const std::string &metaPath) const;

    bool ensureCoarseReady() const;
    bool loadCoarseCache(const std::string &coarsePath) const;
    void saveCoarseCache(const std::string &coarsePath) const;
    void buildSmoothCoarseGrid() const;

    bool loadOrFetchCompressedBlock(uint32_t blockIdx,
                                    std::vector<uint8_t> &outComp) const;
    bool decodeBlockBytes(uint32_t blockIdx,
                          const std::vector<uint8_t> &compBytes,
                          std::vector<float> &outPixels) const;
    bool fetchAndDecodeBlock(uint32_t blockIdx,
                             std::vector<float> &outPixels) const;
    bool samplePixelRaw(int64_t px, int64_t py, double &outVal) const;
    bool isNoDataPixel(double v) const;

    std::string urlOrPath_;
    std::string blockCacheDir_;
    bool isRemote_{false};
    bool open_{false};

    bool littleEndian_{true};
    bool isBigTiff_{false};

    uint32_t width_{0};
    uint32_t height_{0};
    uint32_t blockWidth_{0};
    uint32_t blockHeight_{0};
    uint32_t blocksAcross_{0};
    uint32_t blocksDown_{0};
    bool isTiled_{false};

    uint16_t bitsPerSample_{16};
    uint16_t sampleFormat_{1}; // 1=uint, 2=int, 3=float
    uint16_t samplesPerPixel_{1};
    uint16_t compression_{1}; // 1=none, 8/32946=deflate
    uint16_t predictor_{1};   // 1=none, 2=horizontal diff

    double scaleX_{0.0};
    double scaleY_{0.0};
    double tiePixelX_{0.0};
    double tiePixelY_{0.0};
    double tieGeoX_{0.0};
    double tieGeoY_{0.0};
    bool wrapsLongitude_{false};

    bool hasNoData_{false};
    double noDataValue_{0.0};
    bool hasExtraNoData_{false};
    double extraNoDataValue_{0.0};
    bool hasGdalScaleOffset_{false};
    double gdalScale_{1.0};
    double gdalOffset_{0.0};

    std::vector<uint64_t> blockOffsets_;
    std::vector<uint64_t> blockByteCounts_;

    // Thread-safe bounded LRU cache of decoded blocks (float saves 50% RAM)
    static constexpr size_t kMaxCachedBlocks = 512;
    struct CacheNode {
        uint32_t blockIdx;
        std::vector<float> pixels;
    };
    mutable std::mutex cacheMutex_;
    mutable std::list<CacheNode> lruList_;
    mutable std::unordered_map<uint32_t, std::list<CacheNode>::iterator>
        lruMap_;

    // Per-block in-flight fetch deduplication (prevents duplicate HTTP requests
    // and concurrent disk-cache write races).
    struct InFlight {
        std::mutex mtx;
        std::condition_variable cv;
        bool done{false};
    };
    mutable std::mutex inFlightMutex_;
    mutable std::unordered_map<uint32_t, std::shared_ptr<InFlight>> inFlight_;

    // Lazy 720x180 (0.5 deg) coarse global overview cache
    static constexpr int kCoarseWidth = 720;
    static constexpr int kCoarseHeight = 180;
    mutable std::mutex coarseMutex_;
    mutable std::atomic<int> coarseState_{0}; // 0=uninit, 1=ok, -1=fail
    mutable std::vector<float> coarseGrid_;   // raw grid (NaN = nodata)
    mutable std::vector<float> coarseSmoothGrid_; // harmonically gap-filled grid
};
