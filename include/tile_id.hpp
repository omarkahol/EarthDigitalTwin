#pragma once

#include <cstdint>
#include <functional>
#include <vector>

class EarthCamera;

struct TileId {
    uint8_t z{0};
    uint32_t x{0};
    uint32_t y{0};

    bool operator==(const TileId &o) const {
        return z == o.z && x == o.x && y == o.y;
    }

    TileId parent() const {
        if (z == 0) return *this;
        return {static_cast<uint8_t>(z - 1), x >> 1, y >> 1};
    }
};

struct TileIdHash {
    size_t operator()(const TileId &id) const noexcept {
        uint64_t key = (static_cast<uint64_t>(id.z) << 56) |
                       (static_cast<uint64_t>(id.x) << 28) |
                       static_cast<uint64_t>(id.y);
        return std::hash<uint64_t>{}(key);
    }
};

constexpr double kMaxMercatorLatDeg = 85.05112877980659;
constexpr uint8_t kMaxSourceTileZoom = 14; // Max .pbf zoom served by OpenFreeMap
constexpr uint8_t kMaxVectorTileZoom = 18; // Virtual vector overzoom (up to 16x sharper)

double lonToTileX(double lonDeg, uint8_t z);
double latToTileY(double latDeg, uint8_t z);
double tileXToLon(double x, uint8_t z);
double tileYToLat(double y, uint8_t z);

uint8_t selectTileZoom(double metersPerPixel, double latDeg);

// Computes the visible tiles at the selected zoom level, ordered closest-to-center first.
std::vector<TileId> computeVisibleTiles(const EarthCamera &cam,
                                        double viewportW, double viewportH,
                                        uint8_t &outZoom);
