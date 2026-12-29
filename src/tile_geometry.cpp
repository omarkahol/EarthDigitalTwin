#include "tile_geometry.hpp"

#include "earcut.hpp"

#include <array>
#include <cmath>
#include <cstdint>

namespace {

struct RGBA {
    float r, g, b, a;
};

struct ThemePalette {
    RGBA ice;
    RGBA wood;
    RGBA grass;
    RGBA sand;
    RGBA park;
    RGBA residential;
    RGBA industrial;
    RGBA water;
    RGBA river;
    RGBA building;
    RGBA motorway;
    RGBA primaryRoad;
    RGBA minorRoad;
    RGBA rail;
    RGBA countryBorder;
    RGBA stateBorder;
};

ThemePalette paletteFor(ThemePreset preset) {
    switch (preset) {
    case ThemePreset::CartoLight:
        return {
            .ice = {0.93f, 0.96f, 0.98f, 1.0f},
            .wood = {0.76f, 0.84f, 0.74f, 1.0f},
            .grass = {0.82f, 0.88f, 0.78f, 1.0f},
            .sand = {0.91f, 0.88f, 0.80f, 1.0f},
            .park = {0.76f, 0.86f, 0.75f, 1.0f},
            .residential = {0.84f, 0.83f, 0.81f, 1.0f},
            .industrial = {0.82f, 0.81f, 0.80f, 1.0f},
            .water = {0.58f, 0.75f, 0.88f, 1.0f},
            .river = {0.54f, 0.72f, 0.86f, 1.0f},
            .building = {0.78f, 0.76f, 0.74f, 1.0f},
            .motorway = {0.92f, 0.62f, 0.36f, 0.95f},
            .primaryRoad = {0.95f, 0.80f, 0.50f, 0.92f},
            .minorRoad = {0.98f, 0.98f, 0.97f, 0.90f},
            .rail = {0.55f, 0.55f, 0.58f, 0.75f},
            .countryBorder = {0.36f, 0.34f, 0.44f, 0.85f},
            .stateBorder = {0.52f, 0.52f, 0.60f, 0.55f},
        };
    case ThemePreset::MinimalBorders:
        return {
            .ice = {0.0f, 0.0f, 0.0f, 0.0f},
            .wood = {0.0f, 0.0f, 0.0f, 0.0f},
            .grass = {0.0f, 0.0f, 0.0f, 0.0f},
            .sand = {0.0f, 0.0f, 0.0f, 0.0f},
            .park = {0.0f, 0.0f, 0.0f, 0.0f},
            .residential = {0.0f, 0.0f, 0.0f, 0.0f},
            .industrial = {0.0f, 0.0f, 0.0f, 0.0f},
            .water = {0.025f, 0.045f, 0.080f, 1.0f},
            .river = {0.0f, 0.0f, 0.0f, 0.0f},
            .building = {0.0f, 0.0f, 0.0f, 0.0f},
            .motorway = {0.22f, 0.32f, 0.44f, 0.70f},
            .primaryRoad = {0.16f, 0.24f, 0.34f, 0.55f},
            .minorRoad = {0.12f, 0.18f, 0.26f, 0.40f},
            .rail = {0.0f, 0.0f, 0.0f, 0.0f},
            .countryBorder = {0.55f, 0.86f, 1.00f, 0.92f},
            .stateBorder = {0.34f, 0.60f, 0.82f, 0.60f},
        };
    case ThemePreset::MeteoDark:
    default:
        return {
            .ice = {0.22f, 0.30f, 0.38f, 1.0f},
            .wood = {0.08f, 0.16f, 0.17f, 1.0f},
            .grass = {0.10f, 0.17f, 0.19f, 1.0f},
            .sand = {0.16f, 0.18f, 0.21f, 1.0f},
            .park = {0.08f, 0.18f, 0.18f, 1.0f},
            .residential = {0.12f, 0.17f, 0.24f, 1.0f},
            .industrial = {0.14f, 0.18f, 0.25f, 1.0f},
            .water = {0.035f, 0.075f, 0.135f, 1.0f},
            .river = {0.045f, 0.10f, 0.18f, 1.0f},
            .building = {0.16f, 0.22f, 0.30f, 1.0f},
            .motorway = {0.34f, 0.48f, 0.64f, 0.95f},
            .primaryRoad = {0.25f, 0.36f, 0.49f, 0.90f},
            .minorRoad = {0.19f, 0.28f, 0.38f, 0.85f},
            .rail = {0.26f, 0.30f, 0.38f, 0.75f},
            .countryBorder = {0.42f, 0.78f, 0.98f, 0.85f},
            .stateBorder = {0.32f, 0.56f, 0.76f, 0.55f},
        };
    }
}

struct OverzoomTransform {
    float scale{1.0f};
    float offX{0.0f};
    float offY{0.0f};
    TileId sourceId{};

    static OverzoomTransform forTile(TileId id) {
        OverzoomTransform t;
        t.sourceId = id;
        if (id.z > kMaxSourceTileZoom) {
            const uint8_t shift = id.z - kMaxSourceTileZoom;
            const uint32_t mask = (1u << shift) - 1u;
            t.scale = static_cast<float>(1u << shift);
            t.offX = static_cast<float>(id.x & mask);
            t.offY = static_cast<float>(id.y & mask);
            t.sourceId = {kMaxSourceTileZoom, id.x >> shift, id.y >> shift};
        }
        return t;
    }

    float mapX(float x) const { return x * scale - offX; }
    float mapY(float y) const { return y * scale - offY; }
};

void emitPolygon(std::vector<TileVertex> &out, const MvtPolygon &poly, RGBA c,
                 const OverzoomTransform &xf) {
    if (c.a <= 0.0f || poly.rings.empty() || poly.rings[0].size() < 3) return;

    // Fast AABB reject in overzoomed sub-tile space
    if (xf.scale > 1.0f) {
        float minX = 1e9f, maxX = -1e9f, minY = 1e9f, maxY = -1e9f;
        for (const auto &p : poly.rings[0]) {
            const float x = xf.mapX(p.x);
            const float y = xf.mapY(p.y);
            if (x < minX) minX = x;
            if (x > maxX) maxX = x;
            if (y < minY) minY = y;
            if (y > maxY) maxY = y;
        }
        if (maxX < -0.05f || minX > 1.05f || maxY < -0.05f || minY > 1.05f) {
            return;
        }
    }

    using Point2 = std::array<float, 2>;
    std::vector<std::vector<Point2>> rings;
    rings.reserve(poly.rings.size());

    std::vector<Point2> flatPts;
    for (const auto &ring : poly.rings) {
        if (ring.size() < 3) continue;
        std::vector<Point2> r;
        r.reserve(ring.size());
        for (const auto &p : ring) {
            const Point2 pt{xf.mapX(p.x), xf.mapY(p.y)};
            r.push_back(pt);
            flatPts.push_back(pt);
        }
        rings.push_back(std::move(r));
    }
    if (rings.empty()) return;

    const std::vector<uint32_t> indices = mapbox::earcut<uint32_t>(rings);
    out.reserve(out.size() + indices.size());
    for (uint32_t idx : indices) {
        const auto &pt = flatPts[idx];
        out.push_back({pt[0], pt[1], c.r, c.g, c.b, c.a});
    }
}

void emitPolyline(std::vector<TileVertex> &out, const MvtRing &line,
                  float halfWidth, RGBA c, const OverzoomTransform &xf) {
    if (c.a <= 0.0f || line.size() < 2 || halfWidth <= 0.0f) return;

    for (size_t i = 0; i + 1 < line.size(); ++i) {
        const float ax = xf.mapX(line[i].x);
        const float ay = xf.mapY(line[i].y);
        const float bx = xf.mapX(line[i + 1].x);
        const float by = xf.mapY(line[i + 1].y);

        // Fast segment AABB reject in overzoomed sub-tile space
        if (xf.scale > 1.0f) {
            const float pad = halfWidth + 0.02f;
            if (std::max(ax, bx) < -pad || std::min(ax, bx) > 1.0f + pad ||
                std::max(ay, by) < -pad || std::min(ay, by) > 1.0f + pad) {
                continue;
            }
        }

        const float dx = bx - ax;
        const float dy = by - ay;
        const float len = std::hypot(dx, dy);
        if (len < 1e-6f) continue;

        const float nx = (-dy / len) * halfWidth;
        const float ny = (dx / len) * halfWidth;

        const TileVertex v0{ax + nx, ay + ny, c.r, c.g, c.b, c.a};
        const TileVertex v1{ax - nx, ay - ny, c.r, c.g, c.b, c.a};
        const TileVertex v2{bx + nx, by + ny, c.r, c.g, c.b, c.a};
        const TileVertex v3{bx - nx, by - ny, c.r, c.g, c.b, c.a};

        out.push_back(v0);
        out.push_back(v1);
        out.push_back(v2);
        out.push_back(v2);
        out.push_back(v1);
        out.push_back(v3);
    }
}

bool isTileEdgeSegment(float ax, float ay, float bx, float by) {
    constexpr float kLo = 0.002f;
    constexpr float kHi = 0.998f;
    if (ax <= kLo && bx <= kLo) return true;
    if (ax >= kHi && bx >= kHi) return true;
    if (ay <= kLo && by <= kLo) return true;
    if (ay >= kHi && by >= kHi) return true;
    return false;
}

void emitCoastlineRing(std::vector<TileVertex> &out, const MvtRing &ring,
                       float halfWidth, RGBA c, const OverzoomTransform &xf) {
    if (c.a <= 0.0f || ring.size() < 2 || halfWidth <= 0.0f) return;

    const size_t n = ring.size();
    for (size_t i = 0; i < n; ++i) {
        const MvtPoint &pa = ring[i];
        const MvtPoint &pb = ring[(i + 1) % n];

        // Skip segments whose endpoints both lie on a source tile boundary
        if (isTileEdgeSegment(pa.x, pa.y, pb.x, pb.y)) continue;

        const float ax = xf.mapX(pa.x);
        const float ay = xf.mapY(pa.y);
        const float bx = xf.mapX(pb.x);
        const float by = xf.mapY(pb.y);

        // Also skip segments lying on an overzoomed sub-tile boundary
        if (xf.scale > 1.0f) {
            const float pad = halfWidth + 0.02f;
            if (std::max(ax, bx) < -pad || std::min(ax, bx) > 1.0f + pad ||
                std::max(ay, by) < -pad || std::min(ay, by) > 1.0f + pad) {
                continue;
            }
            if (isTileEdgeSegment(ax, ay, bx, by)) continue;
        }

        const float dx = bx - ax;
        const float dy = by - ay;
        const float len = std::hypot(dx, dy);
        if (len < 1e-6f) continue;

        const float nx = (-dy / len) * halfWidth;
        const float ny = (dx / len) * halfWidth;

        const TileVertex v0{ax + nx, ay + ny, c.r, c.g, c.b, c.a};
        const TileVertex v1{ax - nx, ay - ny, c.r, c.g, c.b, c.a};
        const TileVertex v2{bx + nx, by + ny, c.r, c.g, c.b, c.a};
        const TileVertex v3{bx - nx, by - ny, c.r, c.g, c.b, c.a};

        out.push_back(v0);
        out.push_back(v1);
        out.push_back(v2);
        out.push_back(v2);
        out.push_back(v1);
        out.push_back(v3);
    }
}

template <typename ColorFn>
void emitLayerPolygons(std::vector<TileVertex> &out, const MvtTile &tile,
                       const std::string &layerName, ColorFn colorFn,
                       const OverzoomTransform &xf) {
    const auto it = tile.layers.find(layerName);
    if (it == tile.layers.end()) return;
    for (const auto &feat : it->second.features) {
        const RGBA c = colorFn(feat);
        if (c.a <= 0.0f) continue;
        for (const auto &poly : feat.polygons) {
            emitPolygon(out, poly, c, xf);
        }
    }
}

} // namespace

BuiltTileGeometry buildTileGeometry(TileId id, const MvtTile &tile,
                                    const MapStyle &style) {
    BuiltTileGeometry out;
    out.id = id;
    const uint8_t z = id.z;
    const OverzoomTransform xf = OverzoomTransform::forTile(id);
    // 1 pixel in a 512x512 tile; scale road strokes gently when overzooming so streets stay realistic
    constexpr float kPx = 1.0f / 512.0f;
    const float roadWidthScale = std::sqrt(xf.scale);
    const ThemePalette pal = paletteFor(style.theme);

    // 1. Landcover
    emitLayerPolygons(
        out.baseVerts, tile, "landcover",
        [&](const MvtFeature &f) -> RGBA {
            if (f.className == "ice") return pal.ice;
            if (f.className == "wood") return pal.wood;
            if (f.className == "grass" || f.className == "farmland")
                return pal.grass;
            if (f.className == "sand") return pal.sand;
            return {0.0f, 0.0f, 0.0f, 0.0f};
        },
        xf);

    // 2. Parks & urban landuse
    emitLayerPolygons(
        out.baseVerts, tile, "park",
        [&](const MvtFeature &) -> RGBA { return pal.park; }, xf);

    if (z >= 9) {
        emitLayerPolygons(
            out.baseVerts, tile, "landuse",
            [&](const MvtFeature &f) -> RGBA {
                if (f.className == "residential" || f.className == "suburb" ||
                    f.className == "neighbourhood")
                    return pal.residential;
                if (f.className == "industrial" || f.className == "commercial")
                    return pal.industrial;
                return {0.0f, 0.0f, 0.0f, 0.0f};
            },
            xf);
    }

    // 3. Water (oceans & lakes)
    emitLayerPolygons(
        out.baseVerts, tile, "water",
        [&](const MvtFeature &) -> RGBA { return pal.water; }, xf);

    // 4. Waterways (rivers & canals)
    if (z >= 6 && pal.river.a > 0.0f) {
        if (const auto it = tile.layers.find("waterway"); it != tile.layers.end()) {
            for (const auto &f : it->second.features) {
                const float w =
                    ((f.className == "river") ? 1.1f : 0.65f) * kPx * roadWidthScale;
                for (const auto &line : f.lines) {
                    emitPolyline(out.baseVerts, line, w, pal.river, xf);
                }
            }
        }
    }

    // 5. Buildings (at high city/street zoom)
    if (z >= 13 && pal.building.a > 0.0f) {
        emitLayerPolygons(
            out.baseVerts, tile, "building",
            [&](const MvtFeature &) -> RGBA { return pal.building; }, xf);
    }

    // 6. Transportation (toggleable via style.showRoads)
    if (style.showRoads && z >= 5) {
        if (const auto it = tile.layers.find("transportation");
            it != tile.layers.end()) {
            for (const auto &f : it->second.features) {
                float halfW = 0.0f;
                RGBA col{0.0f, 0.0f, 0.0f, 0.0f};

                if (f.className == "motorway" || f.className == "trunk") {
                    halfW = ((z >= 10) ? 1.4f : 0.85f) * kPx * roadWidthScale;
                    col = pal.motorway;
                } else if (f.className == "primary" || f.className == "secondary") {
                    if (z < 8) continue;
                    halfW = ((z >= 12) ? 1.1f : 0.75f) * kPx * roadWidthScale;
                    col = pal.primaryRoad;
                } else if (f.className == "tertiary" || f.className == "minor" ||
                           f.className == "service") {
                    if (z < 11) continue;
                    halfW = 0.70f * kPx * roadWidthScale;
                    col = pal.minorRoad;
                } else if (f.className == "rail") {
                    if (z < 10) continue;
                    halfW = 0.55f * kPx * roadWidthScale;
                    col = pal.rail;
                } else {
                    continue;
                }

                for (const auto &line : f.lines) {
                    emitPolyline(out.baseVerts, line, halfW, col, xf);
                }
            }
        }
    }

    // 7. Admin Boundaries & Highlighted Coastlines -> Overlay layer (toggleable via style.showBoundaries)
    if (style.showBoundaries) {
        if (const auto it = tile.layers.find("water"); it != tile.layers.end()) {
            const float coastHalfW = (z <= 3) ? 1.0f * kPx : 1.15f * kPx;
            for (const auto &f : it->second.features) {
                for (const auto &poly : f.polygons) {
                    for (const auto &ring : poly.rings) {
                        emitCoastlineRing(out.overlayVerts, ring, coastHalfW,
                                          pal.countryBorder, xf);
                    }
                }
            }
        }
        if (const auto it = tile.layers.find("boundary"); it != tile.layers.end()) {
            for (const auto &f : it->second.features) {
                if (f.maritime == 1) continue;
                if (f.adminLevel == 2) {
                    const float halfW = (z <= 3) ? 1.1f * kPx : 1.3f * kPx;
                    for (const auto &line : f.lines) {
                        emitPolyline(out.overlayVerts, line, halfW,
                                     pal.countryBorder, xf);
                    }
                } else if (f.adminLevel == 4 && z >= 4) {
                    const float halfW = 0.8f * kPx;
                    for (const auto &line : f.lines) {
                        emitPolyline(out.overlayVerts, line, halfW,
                                     pal.stateBorder, xf);
                    }
                }
            }
        }
    }

    return out;
}

namespace {

bool isLatinPrintable(const std::string &utf8) {
    if (utf8.empty()) return false;
    bool hasLetter = false;
    size_t i = 0;
    while (i < utf8.size()) {
        const uint8_t c0 = static_cast<uint8_t>(utf8[i++]);
        uint32_t cp = 0;
        if (c0 < 0x80) {
            cp = c0;
        } else if ((c0 & 0xE0) == 0xC0 && i < utf8.size()) {
            const uint8_t c1 = static_cast<uint8_t>(utf8[i++]);
            cp = ((c0 & 0x1Fu) << 6) | (c1 & 0x3Fu);
        } else {
            // 3- or 4-byte UTF-8 (CJK, Arabic, Cyrillic, etc.) -> skip to avoid tofu boxes
            return false;
        }
        // Allow ASCII + Latin-1 Supplement + Latin Extended-A/B (<= 0x024F)
        if (cp > 0x024F) return false;
        if ((cp >= 'A' && cp <= 'Z') || (cp >= 'a' && cp <= 'z') ||
            (cp >= 0xC0 && cp <= 0x24F)) {
            hasLetter = true;
        }
    }
    return hasLetter;
}

std::string pickEnglishName(const MvtFeature &f) {
    if (isLatinPrintable(f.nameEn)) return f.nameEn;
    if (isLatinPrintable(f.nameLatin)) return f.nameLatin;
    if (isLatinPrintable(f.name)) return f.name;
    return {};
}

} // namespace

std::vector<MapLabel> extractTileLabels(TileId id, const MvtTile &tile) {
    std::vector<MapLabel> labels;
    const OverzoomTransform xf = OverzoomTransform::forTile(id);
    const TileId srcId = xf.sourceId;

    auto inSubTile = [&](float x, float y, float margin) {
        const float mx = xf.mapX(x);
        const float my = xf.mapY(y);
        return mx >= margin && mx <= 1.0f - margin && my >= margin &&
               my <= 1.0f - margin;
    };

    // 1. Place labels (countries, states, cities, towns, villages, suburbs, neighbourhoods)
    if (const auto it = tile.layers.find("place"); it != tile.layers.end()) {
        for (const auto &f : it->second.features) {
            if (f.points.empty()) continue;
            const std::string text = pickEnglishName(f);
            if (text.empty()) continue;

            LabelKind kind = LabelKind::Town;
            int defaultRank = 10;
            if (f.className == "country") {
                kind = LabelKind::Country;
                defaultRank = 3;
            } else if (f.className == "state" || f.className == "province") {
                kind = LabelKind::State;
                defaultRank = 5;
            } else if (f.className == "city") {
                kind = LabelKind::City;
                defaultRank = 6;
            } else if (f.className == "town" || f.className == "village") {
                kind = LabelKind::Town;
                defaultRank = (f.className == "town") ? 8 : 12;
            } else if (f.className == "suburb" || f.className == "quarter" ||
                       f.className == "neighbourhood" ||
                       f.className == "hamlet" || f.className == "island") {
                kind = LabelKind::Suburb;
                defaultRank = (f.className == "suburb") ? 10 : 14;
            } else {
                continue;
            }

            const MvtPoint &pt = f.points[0];
            if (!inSubTile(pt.x, pt.y, 0.0f)) continue;

            MapLabel lbl;
            lbl.lonDeg = tileXToLon(static_cast<double>(srcId.x) + pt.x, srcId.z);
            lbl.latDeg = tileYToLat(static_cast<double>(srcId.y) + pt.y, srcId.z);
            lbl.text = text;
            lbl.kind = kind;
            lbl.rank = (f.rank > 0) ? static_cast<int>(f.rank) : defaultRank;
            labels.push_back(std::move(lbl));
        }
    }

    // 2. Water names (oceans, seas, major lakes)
    if (const auto it = tile.layers.find("water_name");
        it != tile.layers.end()) {
        for (const auto &f : it->second.features) {
            if (f.points.empty()) continue;
            const std::string text = pickEnglishName(f);
            if (text.empty()) continue;

            const MvtPoint &pt = f.points[0];
            if (!inSubTile(pt.x, pt.y, 0.0f)) continue;

            MapLabel lbl;
            lbl.lonDeg = tileXToLon(static_cast<double>(srcId.x) + pt.x, srcId.z);
            lbl.latDeg = tileYToLat(static_cast<double>(srcId.y) + pt.y, srcId.z);
            lbl.text = text;
            lbl.kind = LabelKind::Water;
            lbl.rank = (f.className == "ocean") ? 1
                       : (f.className == "sea") ? 3
                                                : 8;
            labels.push_back(std::move(lbl));
        }
    }

    // 3. Street & road names (at city/street zoom z >= 10)
    if (id.z >= 10) {
        if (const auto it = tile.layers.find("transportation_name");
            it != tile.layers.end()) {
            for (const auto &f : it->second.features) {
                if (f.lines.empty()) continue;
                const std::string text = pickEnglishName(f);
                if (text.empty()) continue;

                int roadRank = 10;
                if (f.className == "motorway" || f.className == "trunk") {
                    roadRank = 1;
                } else if (f.className == "primary" ||
                           f.className == "secondary") {
                    roadRank = 3;
                } else if (f.className == "tertiary") {
                    roadRank = 5;
                } else if (f.className == "minor" ||
                           f.className == "residential" ||
                           f.className == "pedestrian" ||
                           f.className == "service") {
                    if (id.z < 12) continue;
                    roadRank = 8;
                } else {
                    continue;
                }

                // Anchor label at the midpoint of the longest visible line inside this sub-tile
                const MvtRing *bestLine = nullptr;
                float bestLen = 0.0f;
                for (const auto &line : f.lines) {
                    if (line.size() < 2) continue;
                    const MvtPoint &mid = line[line.size() / 2];
                    if (!inSubTile(mid.x, mid.y, 0.04f)) continue;
                    const float len = std::hypot(
                        line.back().x - line.front().x,
                        line.back().y - line.front().y);
                    if (len > bestLen) {
                        bestLen = len;
                        bestLine = &line;
                    }
                }
                if (!bestLine) continue;

                const MvtPoint &mid = (*bestLine)[bestLine->size() / 2];
                MapLabel lbl;
                lbl.lonDeg =
                    tileXToLon(static_cast<double>(srcId.x) + mid.x, srcId.z);
                lbl.latDeg =
                    tileYToLat(static_cast<double>(srcId.y) + mid.y, srcId.z);
                lbl.text = text;
                lbl.kind = LabelKind::Street;
                lbl.rank = roadRank;
                labels.push_back(std::move(lbl));
            }
        }
    }

    return labels;
}
