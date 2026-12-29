#include "tile_id.hpp"

#include "camera.hpp"

#include <glm/glm.hpp>

#include <algorithm>
#include <cmath>
#include <numbers>
#include <unordered_set>

namespace {

constexpr double kPi = std::numbers::pi_v<double>;
constexpr double kDegToRad = kPi / 180.0;
constexpr double kRadToDeg = 180.0 / kPi;

} // namespace

double lonToTileX(double lonDeg, uint8_t z) {
    double n = static_cast<double>(1u << z);
    double wrapped = std::fmod(lonDeg + 180.0, 360.0);
    if (wrapped < 0.0) wrapped += 360.0;
    return (wrapped / 360.0) * n;
}

double latToTileY(double latDeg, uint8_t z) {
    double clamped = std::clamp(latDeg, -kMaxMercatorLatDeg, kMaxMercatorLatDeg);
    double latRad = clamped * kDegToRad;
    double n = static_cast<double>(1u << z);
    double merc = std::log(std::tan(latRad) + 1.0 / std::cos(latRad));
    return (1.0 - merc / kPi) * 0.5 * n;
}

double tileXToLon(double x, uint8_t z) {
    double n = static_cast<double>(1u << z);
    return (x / n) * 360.0 - 180.0;
}

double tileYToLat(double y, uint8_t z) {
    double n = static_cast<double>(1u << z);
    double merc = kPi * (1.0 - 2.0 * y / n);
    return std::atan(std::sinh(merc)) * kRadToDeg;
}

uint8_t selectTileZoom(double metersPerPixel, double latDeg) {
    // 512px tile atlas target resolution
    constexpr double kTilePixels = 512.0;
    constexpr double kEarthCircumference =
        2.0 * kPi * EarthCamera::kEarthRadiusMeters;
    const double cosLat =
        std::max(std::cos(std::clamp(latDeg, -85.0, 85.0) * kDegToRad), 0.15);
    const double z0MetersPerPx = (kEarthCircumference * cosLat) / kTilePixels;
    if (metersPerPixel <= 0.0) return kMaxVectorTileZoom;
    const double zFloat = std::log2(z0MetersPerPx / metersPerPixel);
    const int zInt =
        std::clamp(static_cast<int>(std::round(zFloat)), 1,
                   static_cast<int>(kMaxVectorTileZoom));
    return static_cast<uint8_t>(zInt);
}

std::vector<TileId> computeVisibleTiles(const EarthCamera &cam,
                                        double viewportW, double viewportH,
                                        uint8_t &outZoom) {
    outZoom = selectTileZoom(cam.metersPerPixel(viewportH), cam.latDeg());
    const uint32_t dim = 1u << outZoom;

    const double centerTx = lonToTileX(cam.lonDeg(), outZoom);
    const double centerTy = latToTileY(cam.latDeg(), outZoom);

    auto sortByCenterDist = [&](std::vector<TileId> &tiles) {
        std::sort(tiles.begin(), tiles.end(), [&](const TileId &a, const TileId &b) {
            auto dist2 = [&](const TileId &t) {
                double dx = std::abs((t.x + 0.5) - centerTx);
                dx = std::min(dx, static_cast<double>(dim) - dx);
                double dy = (t.y + 0.5) - centerTy;
                return dx * dx + dy * dy;
            };
            return dist2(a) < dist2(b);
        });
    };

    // For low zooms (z <= 2), all tiles fit easily (4 or 16 tiles total)
    if (outZoom <= 2) {
        std::vector<TileId> all;
        all.reserve(static_cast<size_t>(dim) * dim);
        for (uint32_t y = 0; y < dim; ++y) {
            for (uint32_t x = 0; x < dim; ++x) {
                all.push_back({outZoom, x, y});
            }
        }
        sortByCenterDist(all);
        return all;
    }

    // Raycast a grid of screen points onto the analytical sphere
    const double h = cam.altitudeRadiusUnits();
    const double c = h * (h + 2.0);
    const double onePlusH = 1.0 + h;
    const double tanHalfFov = std::tan(cam.fovYRad() * 0.5);
    const double aspect = viewportW / std::max(viewportH, 1.0);

    const glm::dvec3 east = cam.localEast();
    const glm::dvec3 north = cam.localNorth();
    const glm::dvec3 normal = cam.surfaceNormal();

    std::unordered_set<TileId, TileIdHash> uniqueTiles;
    constexpr int kSamples = 13;

    for (int sy = 0; sy < kSamples; ++sy) {
        const double ndcY =
            -1.0 + 2.0 * (static_cast<double>(sy) / (kSamples - 1));
        for (int sx = 0; sx < kSamples; ++sx) {
            const double ndcX =
                -1.0 + 2.0 * (static_cast<double>(sx) / (kSamples - 1));

            glm::dvec3 d = glm::normalize(
                glm::dvec3(ndcX * aspect * tanHalfFov, ndcY * tanHalfFov, -1.0));
            const double rPerp2 = d.x * d.x + d.y * d.y;
            const double disc = 1.0 - (onePlusH * onePlusH) * rPerp2;

            glm::dvec3 pLocal;
            if (disc >= 0.0) {
                const double m = -onePlusH * d.z;
                const double t = c / (m + std::sqrt(disc));
                pLocal = glm::normalize(
                    glm::dvec3(t * d.x, t * d.y, 1.0 + h + t * d.z));
            } else {
                // Clamp ray to the limb tangent point so horizon tiles are included
                const double rPerp = std::sqrt(std::max(rPerp2, 1e-12));
                const double sinLimb = 1.0 / onePlusH;
                const double cosLimb = std::sqrt(std::max(1.0 - sinLimb * sinLimb, 0.0));
                pLocal = glm::dvec3((d.x / rPerp) * cosLimb,
                                    (d.y / rPerp) * cosLimb, sinLimb);
            }

            const glm::dvec3 pWorld =
                glm::normalize(pLocal.x * east + pLocal.y * north + pLocal.z * normal);
            const double latDeg =
                std::asin(std::clamp(pWorld.y, -1.0, 1.0)) * kRadToDeg;
            const double lonDeg = std::atan2(-pWorld.z, pWorld.x) * kRadToDeg;

            const double tx = lonToTileX(lonDeg, outZoom);
            const double ty = latToTileY(latDeg, outZoom);
            const uint32_t ix = static_cast<uint32_t>(std::floor(tx)) % dim;
            const uint32_t iy = static_cast<uint32_t>(
                std::clamp(std::floor(ty), 0.0, static_cast<double>(dim - 1)));
            uniqueTiles.insert({outZoom, ix, iy});
        }
    }

    // Add a 1-tile neighbor margin around the center tile so edges never flicker
    const uint32_t cx = static_cast<uint32_t>(std::floor(centerTx)) % dim;
    const uint32_t cy = static_cast<uint32_t>(
        std::clamp(std::floor(centerTy), 0.0, static_cast<double>(dim - 1)));
    for (int dy = -1; dy <= 1; ++dy) {
        const int ny = static_cast<int>(cy) + dy;
        if (ny < 0 || ny >= static_cast<int>(dim)) continue;
        for (int dx = -1; dx <= 1; ++dx) {
            const uint32_t nx = (cx + dim + static_cast<uint32_t>(dx)) % dim;
            uniqueTiles.insert({outZoom, nx, static_cast<uint32_t>(ny)});
        }
    }

    std::vector<TileId> result(uniqueTiles.begin(), uniqueTiles.end());
    sortByCenterDist(result);

    // Cap to a reasonable visible budget
    constexpr size_t kMaxVisibleTiles = 48;
    if (result.size() > kMaxVisibleTiles) {
        result.resize(kMaxVisibleTiles);
    }
    return result;
}
