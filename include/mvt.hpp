#pragma once

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

struct MvtPoint {
    float x;
    float y;
};

using MvtRing = std::vector<MvtPoint>;

// A polygon with ring[0] = exterior, ring[1..] = holes (normalized to [0, 1] tile space)
struct MvtPolygon {
    std::vector<MvtRing> rings;
};

struct MvtFeature {
    enum class GeomType : uint8_t { Unknown = 0, Point = 1, LineString = 2, Polygon = 3 };

    GeomType type{GeomType::Unknown};
    std::string className;
    std::string name;
    std::string nameEn;
    std::string nameLatin;
    int64_t adminLevel{0};
    int64_t maritime{0};
    int64_t rank{0};

    std::vector<MvtPoint> points;
    std::vector<MvtRing> lines;
    std::vector<MvtPolygon> polygons;
};

struct MvtLayer {
    std::string name;
    uint32_t extent{4096};
    std::vector<MvtFeature> features;
};

struct MvtTile {
    std::unordered_map<std::string, MvtLayer> layers;
};

// Decodes raw (optionally gzip-compressed) Mapbox Vector Tile v2 protobuf bytes.
bool decodeMvtTile(const uint8_t *data, size_t size, MvtTile &outTile);
