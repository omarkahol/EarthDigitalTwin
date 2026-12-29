#pragma once

#include "map_style.hpp"
#include "mvt.hpp"
#include "tile_id.hpp"

#include <cstdint>
#include <string>
#include <vector>

struct TileVertex {
    float x, y;       // Tile-local [0, 1]^2 (y=0 north, y=1 south)
    float r, g, b, a; // RGBA color
};

enum class LabelKind : uint8_t {
    Country = 0,
    State = 1,
    City = 2,
    Town = 3,
    Suburb = 4,
    Water = 5,
    Street = 6,
};

struct MapLabel {
    double latDeg{0.0};
    double lonDeg{0.0};
    std::string text;
    LabelKind kind{LabelKind::City};
    int rank{10};
};

struct BuiltTileGeometry {
    TileId id;
    std::vector<TileVertex> baseVerts;    // Landcover, parks, water, roads, buildings
    std::vector<TileVertex> overlayVerts; // Admin boundaries (country/state)
};

// Triangulates polygons (earcut) and expands polylines using the active MapStyle.
BuiltTileGeometry buildTileGeometry(TileId id, const MvtTile &tile,
                                    const MapStyle &style);

// Extracts English/Latin country, state, city, town, suburb, water, and street labels.
std::vector<MapLabel> extractTileLabels(TileId id, const MvtTile &tile);
