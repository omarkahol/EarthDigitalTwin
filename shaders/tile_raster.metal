#include <metal_stdlib>
using namespace metal;

struct TileVertexIn {
    float2 pos   [[attribute(0)]];
    float4 color [[attribute(1)]];
};

struct TileVertexOut {
    float4 position [[position]];
    float4 color;
};

vertex TileVertexOut tile_raster_vs(TileVertexIn in [[stage_in]]) {
    TileVertexOut out;
    // Tile space [0, 1]^2 (y=0 north, y=1 south) -> Metal NDC [-1, 1]^2 (y=+1 top/v=0)
    out.position = float4(in.pos.x * 2.0 - 1.0, 1.0 - in.pos.y * 2.0, 0.0, 1.0);
    out.color = in.color;
    return out;
}

fragment float4 tile_raster_fs(TileVertexOut in [[stage_in]]) {
    return in.color;
}
