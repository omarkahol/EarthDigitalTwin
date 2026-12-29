#include <metal_stdlib>
using namespace metal;

struct HudVertexIn {
    float2 pos   [[attribute(0)]];
    float4 color [[attribute(1)]];
};

struct HudVertexOut {
    float4 position [[position]];
    float4 color;
};

struct HudUniforms {
    float2 viewportSize;
    float2 _pad;
};

vertex HudVertexOut hud_vs(
    HudVertexIn in [[stage_in]],
    constant HudUniforms &u [[buffer(0)]]) {
    HudVertexOut out;
    float2 ndc = float2(
        (in.pos.x / u.viewportSize.x) * 2.0 - 1.0,
        1.0 - (in.pos.y / u.viewportSize.y) * 2.0);
    out.position = float4(ndc, 0.0, 1.0);
    out.color = in.color;
    return out;
}

fragment float4 hud_fs(HudVertexOut in [[stage_in]]) {
    return in.color;
}
